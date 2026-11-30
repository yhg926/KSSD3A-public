#ifndef KSSD_SKETCH_CONSENSUS_H
#define KSSD_SKETCH_CONSENSUS_H
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <err.h>

#define CONSENSUS_FILE "comblco.consensus"
#define CONSENSUS_META "lcofiles.consensus"
#define CONSENSUS_MAGIC UINT32_C(0x434e5331)

/* Low 20 bits: ten modal bases. Bits 20..29: corresponding reliable positions.
 * Position zero is the most significant object base, as in command_snp.c. */
static inline uint32_t consensus_word(const uint64_t *keys, const uint32_t *counts,
                                      size_t n)
{
    if (n == 1)
        return (uint32_t)(keys[0] & 0xfffff) | (counts[0] >= 4 ? 0x3ff00000u : 0);
    uint64_t bases[10][4] = {{0}}, total = 0;
    for (size_t i = 0; i < n; ++i) {
        if (UINT64_MAX - total < counts[i]) errx(2, "consensus count overflow");
        total += counts[i];
        for (unsigned p = 0; p < 10; ++p)
            bases[p][(keys[i] >> (2*(9-p))) & 3] += counts[i];
    }
    uint32_t word = 0;
    for (unsigned p = 0; p < 10; ++p) {
        unsigned mode = 0;
        for (unsigned b = 1; b < 4; ++b)
            if (bases[p][b] > bases[p][mode]) mode = b;
        word |= mode << (2*(9-p));
        /* max >= ceil(0.9*total), avoiding multiplication overflow. */
        if (total >= 4 && bases[p][mode] >= total - total/10)
            word |= 1u << (20+p);
    }
    return word;
}

/* Same retained keys as lower -> remove conflicting contexts -> upper.
 * Scan once to size the sidecar, then summarize only surviving contexts before
 * in-place compaction destroys their competing low-count objects. */
static inline uint32_t *consensus_filter(uint64_t *keys, uint32_t *counts,
                                         size_t *len, uint32_t lower, uint32_t upper)
{
    size_t kept = 0;
    for (size_t i = 0, j; i < *len; i = j) {
        j = i; size_t good = 0, chosen = i;
        while (j < *len && (keys[j] >> 20) == (keys[i] >> 20)) {
            if (counts[j] >= lower) { ++good; chosen = j; }
            ++j;
        }
        kept += good == 1 && (!upper || counts[chosen] <= upper);
    }
    if (kept > SIZE_MAX/sizeof(uint32_t)) errx(2, "consensus allocation overflow");
    uint32_t *words = malloc((kept ? kept : 1)*sizeof(*words));
    if (!words) err(2, "consensus allocation");
    size_t out = 0;
    for (size_t i = 0, j; i < *len; i = j) {
        j = i; size_t good = 0, chosen = i;
        while (j < *len && (keys[j] >> 20) == (keys[i] >> 20)) {
            if (counts[j] >= lower) { ++good; chosen = j; }
            ++j;
        }
        if (good != 1 || (upper && counts[chosen] > upper)) continue;
        words[out] = consensus_word(keys+i, counts+i, j-i);
        keys[out] = keys[chosen]; counts[out] = counts[chosen]; ++out;
    }
    if (out != kept) errx(2, "consensus compaction mismatch");
    *len = kept;
    return words;
}
#endif
