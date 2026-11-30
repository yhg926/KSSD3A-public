#include "reads_qc_smooth.h"
#include <math.h>

static long double log_step(uint32_t c, long double size, long double log_factor)
{
    if (size == 0)
        return log_factor - logl((long double)c + 1);
    return logl((long double)c + size) - logl((long double)c + 1)
           - log_factor;
}

reads_qc_smooth_result_t reads_qc_check_smooth(
    const uint32_t *counts, const uint64_t *freqs, size_t n,
    uint32_t lower, uint32_t upper, long double mean, long double size)
{
    reads_qc_smooth_result_t out = {
        .status = QC_SMOOTH_INVALID, .lower = lower, .upper = upper,
        .raw = NAN, .noise = NAN, .excess = NAN,
        .agreement = NAN, .fraction = NAN
    };
    if (!counts || !freqs || lower < 2 || upper < lower ||
        (uint64_t)upper - lower + 1 > READS_QC_SMOOTH_MAX_BINS ||
        !isfinite(mean) || mean <= 0 || !isfinite(size) || size < 0)
        return out;
    out.bins = upper - lower + 1;
    size_t first = n;
    /* The representation fraction excludes singletons and doubletons on both
     * sides; fit and roughness still use the complete candidate interval. */
    for (size_t i = 0; i < n; ++i) {
        if (!counts[i] || (i && counts[i] <= counts[i - 1]))
            return out;
        if (counts[i] >= READS_QC_SMOOTH_FRACTION_MIN_OCCURRENCE) {
            if (UINT64_MAX - out.fraction_total_types < freqs[i])
                return out;
            out.fraction_total_types += freqs[i];
            if (counts[i] >= lower && counts[i] <= upper)
                out.fraction_range_types += freqs[i];
        }
        if (counts[i] >= lower) {
            if (first == n)
                first = i;
            if (counts[i] <= upper) {
                if (UINT64_MAX - out.types < freqs[i])
                    return out;
                out.types += freqs[i];
            }
        }
    }
    if (out.fraction_total_types)
        out.fraction = (long double)out.fraction_range_types / out.fraction_total_types;
    if (out.bins < 3 || !out.types) {
        out.status = out.bins < READS_QC_SMOOTH_MIN_BINS
                     ? QC_SMOOTH_FEW_BINS : QC_SMOOTH_FEW_TYPES;
        return out;
    }

    /* Online log-sum-exp normalizes even a far-tail interval. No dense array,
     * factorial evaluation, or underflow-prone forward PMF multiplication. */
    const long double log_factor = size == 0 ? logl(mean) : log1pl(size / mean);
    long double lp = 0, top = 0, sum = 1;
    for (uint32_t j = 1; j < out.bins; ++j) {
        lp += log_step(lower + j - 1, size, log_factor);
        if (lp > top) {
            sum = sum * expl(top - lp) + 1;
            top = lp;
        } else {
            sum += expl(lp - top);
        }
    }
    if (!isfinite(top) || !isfinite(sum) || sum <= 0)
        return out;

    long double h[3] = {0}, expected[3] = {0}, residual[3] = {0};
    long double ss = 0, variance = 0, norm = 0, absolute_residual = 0;
    size_t i = first;
    lp = 0;
    for (uint32_t j = 0; j < out.bins; ++j) {
        const uint32_t c = lower + j;
        if (j)
            lp += log_step(c - 1, size, log_factor);
        const unsigned slot = j % 3;
        h[slot] = i < n && counts[i] == c ? freqs[i++] : 0;
        expected[slot] = out.types * expl(lp - top) / sum;
        residual[slot] = h[slot] - expected[slot];
        absolute_residual += fabsl(residual[slot]);
        if (j >= 2) {
            const unsigned left = (j - 2) % 3, mid = (j - 1) % 3;
            const long double z = residual[mid] - (residual[left] + residual[slot]) / 2;
            ss += z * z;
            variance += h[mid] + (h[left] + h[slot]) / 4;
            norm += expected[mid] * expected[mid];
        }
    }
    if (!isfinite(ss) || !isfinite(norm) || norm <= 0)
        return out;
    out.raw = sqrtl(ss / norm);
    out.noise = sqrtl(variance / norm);
    out.excess = sqrtl(fmaxl(0, (ss - variance) / norm));
    out.agreement = fmaxl(0, fminl(1, 1 - absolute_residual / (2.0L * out.types)));
    if (out.bins < READS_QC_SMOOTH_MIN_BINS)
        out.status = QC_SMOOTH_FEW_BINS;
    else if (out.types < READS_QC_SMOOTH_MIN_TYPES)
        out.status = QC_SMOOTH_FEW_TYPES;
    else if (out.noise > READS_QC_SMOOTH_MAX_NOISE)
        out.status = QC_SMOOTH_NOISY;
    else if (out.raw > READS_QC_SMOOTH_MAX_RAW || out.excess > READS_QC_SMOOTH_MAX_EXCESS)
        out.status = QC_SMOOTH_ROUGH;
    else if (out.agreement < READS_QC_SMOOTH_MIN_AGREEMENT)
        out.status = QC_SMOOTH_POOR_FIT;
    else if (!out.fraction_total_types || out.fraction < READS_QC_SMOOTH_MIN_FRACTION)
        out.status = QC_SMOOTH_LOW_FRACTION;
    else
        out.status = QC_SMOOTH_PASS;
    return out;
}

const char *reads_qc_smooth_reason(reads_qc_smooth_status_t status)
{
    switch (status) {
    case QC_SMOOTH_FEW_BINS: return "too_few_bins";
    case QC_SMOOTH_FEW_TYPES: return "too_few_types";
    case QC_SMOOTH_NOISY: return "insufficient_count_support";
    case QC_SMOOTH_ROUGH: return "rough_range";
    case QC_SMOOTH_PASS: return "smooth_supported_range";
    case QC_SMOOTH_POOR_FIT: return "poor_model_agreement";
    case QC_SMOOTH_LOW_FRACTION: return "insufficient_range_fraction";
    default: return "no_valid_range";
    }
}
