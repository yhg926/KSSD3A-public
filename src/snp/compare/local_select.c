#include "nb_score.c"
#include <fenv.h>

typedef struct {
    uint32_t parent, parents, paths;
    uint8_t context_distance, object_distance, flip, reserved;
} qc_neighbor;
_Static_assert(sizeof(qc_neighbor) == 16, "neighbor layout mismatch");

static long double logadd(long double a, long double b) {
    if (a == -INFINITY) return b;
    if (b == -INFINITY) return a;
    long double hi = fmaxl(a, b), lo = fminl(a, b);
    return hi + log1pl(expl(lo-hi));
}

/* Unconditional finite intervals, not individually normalized components. */
static int intervals(uint32_t n, uint32_t t, long double mu, long double k,
                     long double *num, long double *den) {
    long double q = mu/(mu+k), ln = 0, lt = 0, l4 = 0;
    int status = !(mu > 0 && k > 0 && q > 0 && q < 1);
    if (!status) status = log_beta(4, k, q, &l4);
    if (!status) status = log_beta(t, k, q, &lt);
    if (!status) status = log_beta(n, k, q, &ln);
    if (status || lt-ln >= -1e-4L) {
        if (log_mass_interval(n, t, mu, k, num)) return 2;
    } else *num = ln+logl(-expm1l(lt-ln));
    if (n == 4) { *den = *num; return 0; }
    if (status || lt-l4 >= -1e-4L) {
        if (log_mass_interval(4, t, mu, k, den)) return 2;
    } else *den = l4+logl(-expm1l(lt-l4));
    return 0;
}

int qc_mixture_tail(uint32_t n, uint32_t t, double baseline_mu,
                    const double *fit, double *out) {
    if (!fit || !out || n < 4 || n >= t || !isfinite(baseline_mu) || baseline_mu <= 0)
        return 1;
    for (int j = 0; j < 4; ++j) if (!isfinite(fit[j])) return 1;
    double alpha = fit[0], k = fit[1], h = fit[2], w = fit[3];
    if (alpha <= 0 || k <= 0 || h <= 0 || w < 0 || w > 1) return 1;
    long double num = -INFINITY, den = -INFINITY;
    for (int j = 0; j < 2; ++j) {
        double weight = j ? w : 1-w;
        if (weight == 0) continue;
        /* Preserve the baseline's double-precision mean multiplication. */
        double mean = alpha*baseline_mu;
        if (j) mean = h*mean;
        if (!isfinite(mean) || mean <= 0) return 1;
        long double a, b;
        int status = intervals(n, t, mean, k, &a, &b);
        if (status) return status;
        num = logadd(num, logl(weight)+a);
        den = logadd(den, logl(weight)+b);
    }
    long double result = num-den;
    if (!isfinite(result) || result > 1e-7L) return 2;
    *out = (double)fminl(0, result);
    return 0;
}

int qc_local_select(size_t count, const uint32_t *total, const float *features,
                     size_t stride, size_t major_col, size_t runner_col, size_t q_col,
                     const qc_neighbor *neighbors, const double *fits,
                     uint32_t lower, uint32_t upper, int coverage_on,
                     uint8_t *local, uint8_t *coverage, uint8_t *combined,
                     size_t *bad_row) {
    if (!bad_row || !fits || stride <= major_col || stride <= runner_col || stride <= q_col ||
        (count && (!total || !features || !neighbors || !local || !coverage || !combined)) ||
        (coverage_on && (lower == 0 || upper < lower)) || fegetround() != FE_TONEAREST)
        return 1;
    const double cutoff = log(.001);
    *bad_row = SIZE_MAX;
    for (size_t i = 0; i < count; ++i) {
        *bad_row = i;
        if (total[i] < 4) return 1;
        local[i] = coverage[i] = 1;
        if (coverage_on) {
            double major = features[i*stride+major_col];
            double runner = features[i*stride+runner_col];
            if (!isfinite(major) || !isfinite(runner) || major < 0 || major > 1 || runner < 0 || runner > 1)
                return 1;
            major = nearbyint(major*total[i]);
            runner = nearbyint(runner*total[i]);
            coverage[i] = major >= lower && major <= upper && runner < lower;
        }
        uint32_t parent = neighbors[i].parent;
        unsigned d = neighbors[i].context_distance;
        if (parent != UINT32_MAX && (d == 1 || d == 2)) {
            if (parent >= count || total[parent] <= total[i]) return 1;
            double q = features[(size_t)parent*stride+q_col];
            if (!isfinite(q)) return 1;
            q = pow(fmin(1-1e-12, fmax(1e-12, q)), 1.0/22);
            double rate = (1-q)/(3*q);
            double mean = total[parent] * pow(rate, d);
            double tail;
            int status = qc_mixture_tail(total[i], total[parent], mean, fits+4*(d-1), &tail);
            if (status) return status;
            local[i] = tail < cutoff;
        }
        combined[i] = local[i] && coverage[i];
    }
    *bad_row = SIZE_MAX;
    return 0;
}
