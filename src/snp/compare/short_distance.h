#ifndef QC_SHORT_DISTANCE_H
#define QC_SHORT_DISTANCE_H
#include <stdint.h>

/* Myers single-word recurrence, global unit-cost distance for ACGT <=32.
 * Edlib's MIT implementation is the independent production oracle. */
static int short_distance(const char *q, int nq, const char *p, int np, int cap) {
    if (nq < 0 || nq > 32 || np < 0 || np > 32 || cap < 0) return -2;
    if (nq - np > cap || np - nq > cap) return -1;
    uint64_t peq[4] = {0, 0, 0, 0};
    for (int i = 0; i < nq; ++i)
        peq[((unsigned char)q[i] >> 1) & 3] |= UINT64_C(1) << i;
    if (!nq) return np <= cap ? np : -1;
    uint64_t pv = UINT64_MAX, mv = 0, high = UINT64_C(1) << (nq-1);
    int score = nq;
    for (int j = 0; j < np; ++j) {
        uint64_t eq = peq[((unsigned char)p[j] >> 1) & 3];
        uint64_t xv = eq | mv, xh = (((eq & pv) + pv) ^ pv) | eq;
        uint64_t ph = mv | ~(xh | pv), mh = pv & xh;
        score += !!(ph & high) - !!(mh & high);
        ph = (ph << 1) | 1; mh <<= 1;
        pv = mh | ~(xv | ph); mv = ph & xv;
        /* Each remaining target base can reduce the distance by at most1. */
        if (score - (np-j-1) > cap) return -1;
    }
    return score <= cap ? score : -1;
}
#endif
