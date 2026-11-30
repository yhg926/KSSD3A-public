#include <math.h>
#include <stddef.h>
#include <stdint.h>

static int validate(size_t n, const uint64_t *keys, const uint32_t *total,
                     const uint32_t *support, const uint8_t *keep, uint64_t *selected) {
    if (n > UINT32_MAX || (n && (!keys || !total || !support || !keep))) return 1;
    *selected = 0;
    for (size_t i = 0; i < n; ++i) {
        if (total[i] < 4 || keep[i] > 1 || (i && (keys[i] >> 20) <= (keys[i-1] >> 20))) return 1;
        *selected += keep[i];
    }
    return 0;
}

/* Sorted unique contexts allow a linear merge with constant additional memory. */
int qc_pair_count(size_t na, const uint64_t *a, const uint32_t *ta,
                   const uint32_t *sa, const uint8_t *ka,
                   size_t nb, const uint64_t *b, const uint32_t *tb,
                   const uint32_t *sb, const uint8_t *kb, unsigned fold,
                   uint64_t *counts, double *snps) {
    if (!counts || !snps || fold > 31) return 1;
    uint64_t aa, bb, shared = 0, differences = 0;
    if (validate(na, a, ta, sa, ka, &aa) || validate(nb, b, tb, sb, kb, &bb)) return 1;
    size_t i = 0, j = 0;
    while (i < na && j < nb) {
        uint64_t ac = a[i] >> 20, bc = b[j] >> 20;
        if (ac < bc) { ++i; continue; }
        if (bc < ac) { ++j; continue; }
        if (ka[i] && kb[j]) {
            ++shared;
            uint64_t different = a[i] ^ b[j];
            for (unsigned p = 0; p < 10; ++p) {
                uint32_t as = sa[i*10+p], bs = sb[j*10+p];
                if (as > ta[i] || bs > tb[j]) return 1;
                if ((different & (UINT64_C(3) << (2*p))) &&
                    UINT64_C(10)*as >= UINT64_C(9)*ta[i] &&
                    UINT64_C(10)*bs >= UINT64_C(9)*tb[j]) ++differences;
            }
        }
        ++i; ++j;
    }
    counts[0] = aa; counts[1] = bb; counts[2] = shared; counts[3] = differences;
    *snps = ldexp((double)differences/10., (int)fold);
    return 0;
}
