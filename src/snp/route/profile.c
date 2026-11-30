#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <inttypes.h>
#include <zlib.h>
#include "../../../klib/kseq.h"
#include "../../sketch_rearrange.h"
#include "../../kssdlib_hash.h"
KSEQ_INIT(gzFile, gzread)

typedef struct { uint64_t ctx; uint32_t count; } entry;
static entry *records;
static uint32_t *slots;
static size_t used, capacity, nslots;
static const uint64_t MAGIC = UINT64_C(0x3150524f42454354);
static const uint64_t SEED = 20261130;

static void fail(const char *s) { fprintf(stderr, "%s\n", s); exit(2); }
static int base(unsigned char c) {
    switch (c) {
        case 'A': case 'a': return 0; case 'C': case 'c': return 1;
        case 'G': case 'g': return 2; case 'T': case 't': return 3;
        default: return -1;
    }
}
static void resize(void) {
    size_t next = nslots ? nslots * 2 : 65536;
    if (next > (1u << 27)) fail("context table capacity");
    uint32_t *p = calloc(next, sizeof(*p));
    if (!p) fail("table allocation");
    for (size_t i = 0; i < used; i++) {
        size_t at = mix64(records[i].ctx) & (next - 1);
        while (p[at]) at = (at + 1) & (next - 1);
        p[at] = (uint32_t)i + 1;
    }
    free(slots); slots = p; nslots = next;
}
static void add(uint64_t ctx) {
    if (!nslots || (used + 1) * 4 > nslots * 3) resize();
    size_t at = mix64(ctx) & (nslots - 1);
    while (slots[at]) {
        entry *e = &records[slots[at] - 1];
        if (e->ctx == ctx) {
            if (e->count == UINT32_MAX) fail("context count overflow");
            e->count++; return;
        }
        at = (at + 1) & (nslots - 1);
    }
    if (used == capacity) {
        size_t next = capacity ? capacity * 2 : 65536;
        if (next > (1u << 27)) fail("record capacity");
        void *p = realloc(records, next * sizeof(*records));
        if (!p) fail("record allocation");
        records = p; capacity = next;
    }
    records[used] = (entry){ctx, 1};
    slots[at] = (uint32_t)++used;
}
static int by_ctx(const void *a, const void *b) {
    uint64_t x = ((const entry *)a)->ctx, y = ((const entry *)b)->ctx;
    return (x > y) - (x < y);
}
static int by_hash(const void *a, const void *b) {
    uint64_t x = mix64(((const entry *)a)->ctx ^ SEED);
    uint64_t y = mix64(((const entry *)b)->ctx ^ SEED);
    return x == y ? by_ctx(a, b) : (x > y) - (x < y);
}
static int by_double(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}
static FILE *output(const char *prefix, const char *suffix) {
    size_t n = strlen(prefix) + strlen(suffix) + 1;
    char *path = malloc(n);
    if (!path) fail("path allocation");
    snprintf(path, n, "%s%s", prefix, suffix);
    FILE *f = fopen(path, "wbx"); free(path);
    if (!f) fail("output exists or cannot open");
    return f;
}
static void put(FILE *f, const void *p, size_t n) {
    if (fwrite(p, 1, n, f) != n) fail("output write");
}
static void collect(int argc, char **argv) {
    char *end; long fold = strtol(argv[2], &end, 10);
    if (end == argv[2] || *end || fold < 0 || fold > 24) fail("invalid fold");
    uint64_t mask = generate_coden_pattern64(), reads = 0, windows = 0, sampled = 0;
    uint32_t filter = UINT32_MAX >> fold;
    for (int input = 4; input < argc; input++) {
        gzFile f = gzopen(argv[input], "rb"); if (!f) fail("input open");
        gzbuffer(f, 1u << 20); kseq_t *s = kseq_init(f); int status;
        while ((status = kseq_read(s)) >= 0) {
            if (s->qual.l != s->seq.l) fail("FASTQ quality required");
            uint64_t fw = 0, rv = 0; unsigned valid = 0; reads++;
            for (size_t i = 0; i < s->seq.l; i++) {
                int q = (unsigned char)s->qual.s[i] - 33;
                if (q < 0 || q > 93) fail("invalid quality");
                int b = base((unsigned char)s->seq.s[i]);
                if (b < 0) { fw = rv = 0; valid = 0; continue; }
                fw = (fw << 2) | (unsigned)b;
                rv = (rv >> 2) | ((uint64_t)(b ^ 3) << 62);
                if (valid < 32 && ++valid < 32) continue;
                windows++;
                uint64_t word = (fw & mask) < (rv & mask) ? fw : rv;
                if ((uint32_t)mix64(word & mask) > filter) continue;
                add(reorder_unituple_by_coden_pattern64(word) >> 20); sampled++;
            }
        }
        if (status != -1) fail("truncated FASTQ");
        int err; gzerror(f, &err);
        if (err != Z_OK && err != Z_STREAM_END) fail("gzip error");
        kseq_destroy(s); if (gzclose(f) != Z_OK) fail("input close");
    }
    free(slots); size_t raw = used, retained = 0;
    for (size_t i = 0; i < used; i++) if (records[i].count >= 4) records[retained++] = records[i];
    if (retained) qsort(records, retained, sizeof(*records), by_ctx);
    FILE *ctx = output(argv[3], ".contexts"), *totals = output(argv[3], ".totals");
    for (size_t i = 0; i < retained; i++) {
        put(ctx, &records[i].ctx, 8); put(totals, &records[i].count, 4);
    }
    if (fclose(ctx) || fclose(totals)) fail("array close");
    if (retained) qsort(records, retained, sizeof(*records), by_hash);
    size_t n = retained < 8192 ? retained : 8192;
    if (n) qsort(records, n, sizeof(*records), by_ctx);
    FILE *probe = output(argv[3], ".probe"); uint64_t header[4] = {MAGIC, (uint64_t)fold, n, SEED};
    put(probe, header, sizeof(header));
    for (size_t i = 0; i < n; i++) { put(probe, &records[i].ctx, 8); put(probe, &records[i].count, 4); }
    if (fclose(probe)) fail("probe close");
    printf("{\"reads\":%"PRIu64",\"windows\":%"PRIu64",\"sampled\":%"PRIu64",\"raw_contexts\":%zu,\"retained\":%zu,\"probe\":%zu}\n",
           reads, windows, sampled, raw, retained, n);
    free(records);
}
static entry *load(const char *path, size_t *n, uint64_t *fold) {
    FILE *f = fopen(path, "rb"); uint64_t h[4];
    if (!f || fread(h, sizeof(h), 1, f) != 1 || h[0] != MAGIC || h[1] > 24 || h[2] > 8192 || h[3] != SEED)
        fail("invalid probe header");
    *n = h[2]; *fold = h[1]; entry *p = calloc(*n ? *n : 1, sizeof(*p));
    if (!p) fail("probe allocation");
    for (size_t i = 0; i < *n; i++) {
        if (fread(&p[i].ctx, 8, 1, f) != 1 || fread(&p[i].count, 4, 1, f) != 1 ||
            p[i].ctx >= (UINT64_C(1) << 44) || p[i].count < 4 || (i && p[i].ctx <= p[i-1].ctx))
            fail("invalid probe record");
    }
    if (fgetc(f) != EOF || ferror(f) || fclose(f)) fail("trailing/invalid probe data");
    return p;
}
static double quantile(const double *v, size_t n, double p) {
    double x = (n - 1) * p; size_t i = (size_t)x;
    return i + 1 < n ? v[i] + (v[i+1] - v[i]) * (x - i) : v[i];
}
static void pair(char **argv) {
    size_t na, nb, n[3] = {0}; uint64_t fa, fb;
    entry *a = load(argv[2], &na, &fa), *b = load(argv[3], &nb, &fb);
    if (fa != fb) fail("fold mismatch");
    double *v[3];
    for (unsigned k = 0; k < 3; k++) { v[k] = malloc(8192 * sizeof(double)); if (!v[k]) fail("ratio allocation"); }
    size_t i = 0, j = 0;
    while (i < na && j < nb) {
        if (a[i].ctx < b[j].ctx) { i++; continue; }
        if (a[i].ctx > b[j].ctx) { j++; continue; }
        double x = log2((double)a[i].count / b[j].count);
        unsigned half = 1 + (mix64(a[i].ctx ^ SEED) & 1);
        v[0][n[0]++] = x; v[half][n[half]++] = x; i++; j++;
    }
    double iqr[3] = {0};
    for (unsigned k = 0; k < 3; k++) if (n[k]) {
        qsort(v[k], n[k], sizeof(double), by_double);
        iqr[k] = quantile(v[k], n[k], .75) - quantile(v[k], n[k], .25);
    }
    int sufficient = n[0] >= 256 && n[1] >= 128 && n[2] >= 128;
    int local = sufficient && iqr[1] > 2 && iqr[2] > 2;
    FILE *out = output(argv[4], "");
    if (fprintf(out, "{\"shared\":%zu,\"half0\":%zu,\"half1\":%zu,\"IQR_log2\":%.17g,\"half0_IQR\":%.17g,\"half1_IQR\":%.17g,\"sufficient\":%s,\"local\":%s}\n",
        n[0], n[1], n[2], iqr[0], iqr[1], iqr[2], sufficient ? "true" : "false", local ? "true" : "false") < 0 || fclose(out)) fail("result write");
    free(a); free(b); for (unsigned k = 0; k < 3; k++) free(v[k]);
}
int main(int argc, char **argv) {
    uint32_t one = 1;
    if (*(uint8_t *)&one != 1 || NUM_CODENS != 11) fail("requires frozen little-endian pattern");
    if (argc >= 5 && !strcmp(argv[1], "collect")) collect(argc, argv);
    else if (argc == 5 && !strcmp(argv[1], "pair")) pair(argv);
    else { fprintf(stderr, "usage: profile collect fold prefix FASTQ... | profile pair A.probe B.probe output.json\n"); return 64; }
    return 0;
}
