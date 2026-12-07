#include "phase_counts.h"
#include <errno.h>

typedef struct { uint64_t words[4], hashes[2], counts[2][2]; unsigned differences, ambiguous; } event;
typedef struct { uint64_t hash; size_t event_id; unsigned allele; } target;
static int target_order(const void *a, const void *b) {
    uint64_t x = ((const target *)a)->hash, y = ((const target *)b)->hash;
    return (x > y) - (x < y);
}
static void exact_read(gzFile input, void *buffer, unsigned bytes) {
    if (gzread(input, buffer, bytes) != (int)bytes) ph_die("truncated/corrupt phase index");
}
static uint64_t scan(const char *path, event *events, target *targets, size_t ntargets, unsigned sample) {
    gzFile input = gzopen(path, "rb"); if (!input) ph_die("index input open");
    gzbuffer(input, 1u << 20);
    uint64_t h[10]; exact_read(input, h, sizeof(h));
    if (h[0] != PH_MAGIC || h[1] != 1 || h[2] != PH_SEED || h[3] != 20 || h[4] != 63 ||
        h[5] > PH_MAX_SLOTS || h[7] > 24 || h[8] || h[9] || h[5] > h[6]) ph_die("incompatible phase header");
    uint64_t previous = 0, sum = 0; size_t ix = 0;
    ph_entry block[4096];
    for (uint64_t first = 0; first < h[5];) {
        size_t n = h[5] - first < 4096 ? (size_t)(h[5] - first) : 4096;
        exact_read(input, block, (unsigned)(n * sizeof(*block)));
        for (size_t j = 0; j < n; ++j) {
            ph_entry value = block[j];
            if (!value.count || value.reserved || ((first || j) && value.key <= previous)) ph_die("invalid sorted phase records");
            if (UINT64_MAX - sum < value.count) ph_die("index total overflow");
            sum += value.count; previous = value.key;
            while (ix < ntargets && targets[ix].hash < value.key) ++ix;
            while (ix < ntargets && targets[ix].hash == value.key) {
                target t = targets[ix++]; events[t.event_id].counts[sample][t.allele] = value.count;
            }
        }
        first += n;
    }
    if (sum != h[6] || gzgetc(input) != -1) ph_die("phase total mismatch/trailing data");
    int error; gzerror(input, &error);
    if (error != Z_OK && error != Z_STREAM_END) ph_die("corrupt phase trailer");
    if (gzclose(input) != Z_OK) ph_die("phase input close");
    return h[7];
}
