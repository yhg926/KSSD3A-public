#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* Ranking score only: correlated read counts need empirical validation. */
double qc_support_score(uint32_t total, uint32_t support) {
    if (total < 4 || support > total) return NAN;
    double n = total, s = support;
    double value = (s + 2.0 - 2.0 * sqrt(s * (1.0 - s / n) + 1.0)) / (n + 4.0);
    return fmax(0.0, fmin(1.0, value));
}

int qc_support_scores(size_t length, const uint32_t *totals,
                      const uint32_t *supports, double *scores, size_t *bad) {
    if (!bad || (length && (!totals || !supports || !scores))) return 2;
    *bad = 0;
    for (size_t i = 0; i < length; ++i) {
        if (totals[i] < 4 || supports[i] > totals[i]) {
            *bad = i;
            return 1;
        }
        scores[i] = qc_support_score(totals[i], supports[i]);
    }
    return 0;
}
