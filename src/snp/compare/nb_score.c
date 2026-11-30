#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

/* Log-space probabilities avoid underflow of tiny but nonzero tails. */
static int beta_fraction(long double a, long double b, long double x,
                         long double *answer) {
    const long double tiny = 1e-300L;
    long double c = 1, d = 1 - (a + b) * x / (a + 1);
    if (fabsl(d) < tiny) d = copysignl(tiny, d);
    d = 1 / d;
    long double h = d;
    for (int m = 1; m <= 10000; ++m) {
        long double m2 = 2 * (long double)m;
        long double aa = m * (b - m) * x / ((a + m2 - 1) * (a + m2));
        d = 1 + aa * d;
        if (fabsl(d) < tiny) d = copysignl(tiny, d);
        c = 1 + aa / c;
        if (fabsl(c) < tiny) c = copysignl(tiny, c);
        d = 1 / d;
        h *= d * c;
        aa = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1));
        d = 1 + aa * d;
        if (fabsl(d) < tiny) d = copysignl(tiny, d);
        c = 1 + aa / c;
        if (fabsl(c) < tiny) c = copysignl(tiny, c);
        d = 1 / d;
        long double delta = d * c;
        h *= delta;
        if (!isfinite(h) || h <= 0) return 2;
        if (fabsl(delta - 1) <= 16 * LDBL_EPSILON) {
            *answer = h;
            return 0;
        }
    }
    return 2;
}

static int log_beta(long double a, long double b, long double x,
                    long double *answer) {
    long double front = lgammal(a + b) - lgammal(a) - lgammal(b)
                      + a * logl(x) + b * log1pl(-x);
    long double cf, value;
    int status;
    if (x < (a + 1) / (a + b + 2)) {
        status = beta_fraction(a, b, x, &cf);
        if (status) return status;
        value = front + logl(cf / a);
    } else {
        status = beta_fraction(b, a, 1 - x, &cf);
        if (status) return status;
        long double complement = front + logl(cf / b);
        if (complement >= 0) return 2;
        value = logl(-expm1l(complement));
    }
    if (!isfinite(value) || value > 1e-10L) return 2;
    *answer = fminl(0, value);
    return 0;
}

/* Direct bounded sum is also an independent route when two tails nearly cancel. */
static int log_mass_interval(uint32_t first, uint32_t stop, long double mu,
                             long double k, long double *answer) {
    long double q = mu / (k + mu);
    long double logq = -log1pl(k / mu);
    long double logp = -log1pl(mu / k);
    long double mass = lgammal(first + k) - lgammal(k) - lgammal((long double)first + 1)
                     + k * logp + first * logq;
    long double term = 1, sum = 1;
    uint64_t steps = 0;
    for (uint64_t j = first; j + 1 < stop; ++j) {
        long double ratio = q * (j + k) / (j + 1);
        long double bound = k >= 1 ? ratio : q;
        if (bound < 1 && term * ratio / (1 - bound) <= sum * 1e-15L) break;
        term *= ratio;
        sum += term;
        if (++steps > 200000 || !isfinite(sum)) return 2;
    }
    *answer = mass + logl(sum);
    return isfinite(*answer) ? 0 : 2;
}

int qc_nb_tail(uint32_t child, uint32_t parent, double mean, double dispersion,
               double *answer, uint8_t *fallback) {
    if (!answer || !fallback || child < 4 || child >= parent ||
        !isfinite(mean) || mean <= 0 || !isfinite(dispersion) || dispersion <= 0)
        return 1;
    *fallback = 0;
    if (child == 4) { *answer = 0; return 0; }
    long double mu = mean, k = dispersion, q = mu / (mu + k);
    long double lo = 0, mid = 0, hi = 0;
    int status = !(q > 0 && q < 1);
    if (!status) status = log_beta(4, k, q, &lo);
    if (!status) status = log_beta(child, k, q, &mid);
    if (!status) status = log_beta(parent, k, q, &hi);
    long double result = 0;
    if (!status) {
        long double numerator, denominator;
        if (hi - mid < -1e-4L) {
            numerator = mid + logl(-expm1l(hi - mid));
        } else {
            *fallback = 1;
            if (log_mass_interval(child, parent, mu, k, &numerator)) return 2;
        }
        if (hi - lo < -1e-4L) {
            denominator = lo + logl(-expm1l(hi - lo));
        } else {
            *fallback = 1;
            if (log_mass_interval(4, parent, mu, k, &denominator)) return 2;
        }
        result = numerator - denominator;
    } else {
        *fallback = 1;
        if (log_mass_interval(child, parent, mu, k, &mid) ||
            log_mass_interval(4, parent, mu, k, &lo)) return 2;
        result = mid - lo;
    }
    if (!isfinite(result) || result > 1e-7L) return 2;
    *answer = (double)fminl(0, result);
    return 0;
}

/* Caller-owned arrays: no allocation, global state, FASTQ or reference access. */
int qc_nb_score(size_t size, const uint32_t *child, const uint32_t *parent,
                const double *parent_q, const uint8_t *distance,
                const uint8_t *eligible, const double *coeff, double cutoff,
                double *tail, uint8_t *keep, uint8_t *fallback, size_t *bad_row) {
    if (!coeff || !bad_row || !isfinite(cutoff) || cutoff <= 0 || cutoff >= 1 ||
        (size && (!child || !parent || !parent_q || !distance || !eligible ||
                  !tail || !keep || !fallback))) return 1;
    for (int j = 0; j < 4; ++j) if (!isfinite(coeff[j])) return 1;
    double k = exp(coeff[3]), threshold = log(cutoff);
    if (!isfinite(k) || k <= 0) return 1;
    *bad_row = SIZE_MAX;
    for (size_t i = 0; i < size; ++i) {
        tail[i] = -INFINITY;
        fallback[i] = 0;
        keep[i] = 1;
        if (!eligible[i]) continue;
        *bad_row = i;
        if (distance[i] < 1 || distance[i] > 3 || !isfinite(parent_q[i])) return 1;
        double q = fmax(0, fmin(1, parent_q[i]));
        double e = fmax(1 - pow(q, 1.0 / 22), 1e-8);
        double eta = coeff[0] + coeff[1] * log(e / .02) + coeff[2] * (distance[i] - 1);
        double mean = parent[i] * exp(eta);
        int status = qc_nb_tail(child[i], parent[i], mean, k, tail + i, fallback + i);
        if (status) return status;
        keep[i] = tail[i] < threshold;
    }
    *bad_row = SIZE_MAX;
    return 0;
}
