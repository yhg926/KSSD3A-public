#ifndef COMPACT_PHASE_COUNTS_H
#define COMPACT_PHASE_COUNTS_H
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <zlib.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>
#include <assert.h>
#include "../vendor/klib/ksort.h"
static double ph_seconds(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) { perror("clock_gettime"); exit(2); }
    return t.tv_sec + t.tv_nsec * 1e-9;
}

#ifndef PH_MAX_SLOTS
#define PH_MAX_SLOTS (1u << 26)
#endif
#define PH_SEED UINT64_C(0x6130a647b9d52e81)
#define PH_MAGIC UINT64_C(0x314348504453534b)
typedef __uint128_t ph_word;
typedef struct { uint64_t key; uint32_t count, reserved; } ph_entry;
_Static_assert(sizeof(ph_entry) == 16, "phase record ABI");
#define ph_record_key(v) ((v).key)
KRADIX_SORT_INIT(phase_records, ph_entry, ph_record_key, 8)
static uint64_t *ph_keys;
static uint32_t *ph_counts;
static size_t ph_slots, ph_used;
static uint64_t ph_observations;
static ph_word ph_fw, ph_rv;
static unsigned ph_valid, ph_bad, ph_next;
static unsigned char ph_low[63];

static void ph_die(const char *message) {
    fprintf(stderr, "phase: %s\n", message);
    exit(2);
}
static uint64_t ph_mix(uint64_t x) {
    x ^= x >> 30; x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27; x *= UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}
static ph_word ph_reverse(ph_word x) {
    ph_word y = 0;
    for (unsigned i = 0; i < 63; ++i) { y = (y << 2) | ((x & 3) ^ 3); x >>= 2; }
    return y;
}
static uint64_t ph_hash(ph_word x) {
    return ph_mix((uint64_t)x ^ ph_mix((uint64_t)(x >> 64) ^ PH_SEED));
}
static uint64_t ph_canonical_hash(ph_word x) {
    ph_word reverse = ph_reverse(x);
    return ph_hash(x < reverse ? x : reverse);
}
static void ph_grow(void) {
    size_t next = ph_slots ? ph_slots * 2 : 1024;
    if (next > PH_MAX_SLOTS) ph_die("fingerprint capacity exceeded");
    uint64_t *keys = calloc(next, sizeof(*keys));
    uint32_t *counts = calloc(next, sizeof(*counts));
    if (!keys || !counts) ph_die("fingerprint allocation");
    for (size_t i = 0; i < ph_slots; ++i) if (ph_counts[i]) {
        size_t pos = ph_keys[i] & (next - 1);
        while (counts[pos]) pos = (pos + 1) & (next - 1);
        keys[pos] = ph_keys[i]; counts[pos] = ph_counts[i];
    }
    free(ph_keys); free(ph_counts);
    ph_keys = keys; ph_counts = counts; ph_slots = next;
}
static void ph_add(uint64_t key) {
    if (!ph_slots) ph_grow();
    size_t pos = key & (ph_slots - 1);
    while (ph_counts[pos] && ph_keys[pos] != key) pos = (pos + 1) & (ph_slots - 1);
    if (!ph_counts[pos]) {
        if ((ph_used + 1) * 4 > ph_slots * 3) {
            ph_grow(); pos = key & (ph_slots - 1);
            while (ph_counts[pos]) pos = (pos + 1) & (ph_slots - 1);
        }
        ph_keys[pos] = key; ++ph_used;
    }
    if (ph_counts[pos] == UINT32_MAX || ph_observations == UINT64_MAX) ph_die("count overflow");
    ++ph_counts[pos]; ++ph_observations;
}
static void ph_begin(void) { ph_fw = ph_rv = 0; ph_valid = ph_bad = ph_next = 0; }
static void ph_base(int base_value, int quality) {
    if (base_value < 0) { ph_begin(); return; }
    if (ph_valid >= 63) ph_bad -= ph_low[ph_next];
    ph_low[ph_next] = quality < 20;
    ph_bad += ph_low[ph_next]; ph_next = (ph_next + 1) % 63;
    ph_fw = ((ph_fw << 2) | (unsigned)base_value) & (((ph_word)1 << 126) - 1);
    ph_rv = (ph_rv >> 2) | ((ph_word)(base_value ^ 3) << 124);
    if (ph_valid < 63) ++ph_valid;
    if (ph_valid == 63 && !ph_bad) ph_add(ph_hash(ph_fw < ph_rv ? ph_fw : ph_rv));
}
static int ph_order(const void *a, const void *b) {
    uint64_t x = ((const ph_entry *)a)->key, y = ((const ph_entry *)b)->key;
    return (x > y) - (x < y);
}
static void ph_write(gzFile out, const void *data, size_t bytes) {
    const unsigned char *p = data;
    while (bytes) {
        unsigned n = bytes > (1u << 20) ? (1u << 20) : (unsigned)bytes;
        if (gzwrite(out, p, n) != (int)n) ph_die("index write");
        p += n; bytes -= n;
    }
}
static void ph_finish(const char *prefix, unsigned fold) {
    double stage_start = ph_seconds();
    ph_entry *items = ph_used ? malloc(ph_used * sizeof(*items)) : NULL;
    if (ph_used && !items) ph_die("sort allocation");
    size_t n = 0;
    for (size_t i = 0; i < ph_slots; ++i) if (ph_counts[i])
        items[n++] = (ph_entry){ph_keys[i], ph_counts[i], 0};
    if (n != ph_used) ph_die("internal entry count");
    free(ph_keys); free(ph_counts); ph_keys = NULL; ph_counts = NULL;
    double converted = ph_seconds();
    if (n) radix_sort_phase_records(items, items + n);
    double sorted = ph_seconds();
    size_t length = strlen(prefix) + 16;
    char *path = malloc(length); if (!path) ph_die("path allocation");
    snprintf(path, length, "%s.phase.gz", prefix);
    int fd = open(path, O_WRONLY | O_CREAT | O_EXCL, 0600);
    free(path); if (fd < 0) ph_die("index open (refusing overwrite)");
    gzFile out = gzdopen(fd, "wb1"); if (!out) { close(fd); ph_die("gzip writer"); }
    gzbuffer(out, 1u << 20);
    uint64_t header[10] = {PH_MAGIC, 1, PH_SEED, 20, 63, n, ph_observations, fold, 0, 0};
    ph_write(out, header, sizeof(header)); ph_write(out, items, n * sizeof(*items));
    if (gzclose(out) != Z_OK) ph_die("index close");
    fprintf(stderr, "{\"phase_keys\":%zu,\"phase_observations\":%llu,\"phase_slots\":%zu,\"phase_entry_bytes\":16,\"minimum_word_quality\":20}\n",
            n, (unsigned long long)ph_observations, ph_slots);
    free(items);
    fprintf(stderr, "{\"phase_profile\":true,\"convert_seconds\":%.9f,\"sort_seconds\":%.9f,\"write_seconds\":%.9f}\n",
            converted-stage_start, sorted-converted, ph_seconds()-sorted);
}
#endif
