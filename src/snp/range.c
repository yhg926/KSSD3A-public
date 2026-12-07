#include <stdint.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <err.h>
#include <errno.h>
#include <float.h>
#include "qc/reads_qc_smooth.h"
typedef struct {uint32_t *values; size_t len;} SortedKV_Arrays_t;
static int qsort_comparator_uint32(const void *a,const void *b){uint32_t x=*(const uint32_t*)a,y=*(const uint32_t*)b;return (x>y)-(x<y);}
static void radix_sort_u32_inplace(uint32_t *a, size_t n)
{
    if (n < 2) return;
    uint32_t *tmp = (uint32_t*)malloc(n * sizeof(uint32_t));
    if (!tmp) {
        qsort(a, n, sizeof(uint32_t), qsort_comparator_uint32);
        return;
    }

    size_t cnt[256];
    for (unsigned pass = 0; pass < 4; ++pass) {
        for (int i = 0; i < 256; ++i) cnt[i] = 0;
        const unsigned sh = pass * 8;
        for (size_t i = 0; i < n; ++i) ++cnt[(a[i] >> sh) & 0xFFu];
        size_t sum = 0;
        for (int i = 0; i < 256; ++i) {
            const size_t c = cnt[i];
            cnt[i] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; ++i) {
            const unsigned b = (unsigned)((a[i] >> sh) & 0xFFu);
            tmp[cnt[b]++] = a[i];
        }
        uint32_t *swap = a;
        a = tmp;
        tmp = swap;
    }

    free(tmp);
}

typedef struct count_histogram
{
    uint32_t *counts;
    uint64_t *freqs;
    size_t len;
    uint64_t total;
} count_histogram_t;

typedef struct reads_qc_range
{
    bool valid;
    uint32_t lower;
    uint32_t upper;
    uint32_t mode;
    long double mean;
    long double variance;
    long double nb_size;
} reads_qc_range_t;

typedef struct reads_qc_peak
{
    size_t mode_idx;
    size_t lower_limit_idx;
    size_t valley_idx;
    uint32_t weighted_q25;
    uint32_t weighted_median;
    uint32_t weighted_q75;
    bool has_error_valley;
    bool used_weighted_anchor;
} reads_qc_peak_t;

static long double histogram_smooth_freq(const count_histogram_t *hist, size_t idx);

static void free_count_histogram(count_histogram_t *hist)
{
    free(hist->counts);
    free(hist->freqs);
    *hist = (count_histogram_t){0};
}

static bool reads_qc_debug_enabled(void)
{
    const char *value = getenv("KSSD3_READSQC_DEBUG");
    return value && value[0] != '\0' && strcmp(value, "0") != 0;
}

static void debug_print_count_histogram(const count_histogram_t *hist, const reads_qc_peak_t *peak)
{
    if (!reads_qc_debug_enabled())
        return;

    fprintf(stderr, "\n--readsQC histogram bins=%zu total_distinct=%lu selected_mode=%u",
            hist->len, (unsigned long)hist->total,
            hist->len ? hist->counts[peak->mode_idx] : 0);
    if (peak->weighted_median) {
        fprintf(stderr, " weighted_q25=%u weighted_median=%u weighted_q75=%u",
                peak->weighted_q25, peak->weighted_median, peak->weighted_q75);
    }
    if (peak->has_error_valley) {
        fprintf(stderr, " valley=%u lower_limit=%u",
                hist->counts[peak->valley_idx], hist->counts[peak->lower_limit_idx]);
    }
    fputc('\n', stderr);

    const size_t max_bins = hist->len < 160 ? hist->len : 160;
    for (size_t i = 0; i < max_bins; ++i) {
        fprintf(stderr, "--readsQC hist count=%u distinct=%lu smooth=%.0Lf%s%s\n",
                hist->counts[i], (unsigned long)hist->freqs[i],
                histogram_smooth_freq(hist, i),
                i == peak->mode_idx ? " mode" : "",
                peak->has_error_valley && i == peak->valley_idx ? " valley" : "");
    }
    if (hist->len > max_bins)
        fprintf(stderr, "--readsQC hist truncated after %zu bins\n", max_bins);
}

static count_histogram_t build_count_histogram(const SortedKV_Arrays_t *kv, uint32_t min_count)
{
    count_histogram_t hist = {0};
    if (!kv->len || !kv->values)
        return hist;

    uint32_t *counts = (uint32_t *)malloc(kv->len * sizeof(uint32_t));
    if (!counts)
        err(errno, "%s(): OOM count histogram buffer", __func__);

    size_t selected = 0;
    for (size_t i = 0; i < kv->len; ++i) {
        if (kv->values[i] >= min_count)
            counts[selected++] = kv->values[i];
    }

    if (!selected) {
        free(counts);
        return hist;
    }

    radix_sort_u32_inplace(counts, selected);

    uint64_t *freqs = (uint64_t *)malloc(selected * sizeof(uint64_t));
    if (!freqs)
        err(errno, "%s(): OOM count histogram frequencies", __func__);

    size_t bins = 0;
    counts[bins] = counts[0];
    freqs[bins] = 1;
    for (size_t i = 1; i < selected; ++i) {
        if (counts[i] == counts[bins]) {
            ++freqs[bins];
        } else {
            ++bins;
            counts[bins] = counts[i];
            freqs[bins] = 1;
        }
    }
    ++bins;

    hist.counts = counts;
    hist.freqs = freqs;
    hist.len = bins;
    hist.total = (uint64_t)selected;
    return hist;
}

static bool histogram_weighted_stats(const count_histogram_t *hist, size_t first, size_t last,
                                     uint64_t *mass_out, long double *mean_out,
                                     long double *variance_out)
{
    if (!hist->len || first > last || last >= hist->len)
        return false;

    uint64_t mass = 0;
    long double sum = 0.0L;
    long double sumsq = 0.0L;
    for (size_t i = first; i <= last; ++i) {
        const long double freq = (long double)hist->freqs[i];
        const long double count = (long double)hist->counts[i];
        mass += hist->freqs[i];
        sum += count * freq;
        sumsq += count * count * freq;
    }

    if (!mass)
        return false;

    const long double mean = sum / (long double)mass;
    long double variance = sumsq / (long double)mass - mean * mean;
    if (variance < 0.0L)
        variance = 0.0L;

    if (mass_out) *mass_out = mass;
    if (mean_out) *mean_out = mean;
    if (variance_out) *variance_out = variance;
    return true;
}

static long double negative_binomial_size(long double mean, long double variance)
{
    if (mean <= 0.0L || variance <= mean)
        return 0.0L;
    return (mean * mean) / (variance - mean);
}

static long double log_count_pmf(uint32_t count, long double mean, long double nb_size)
{
    const long double x = (long double)count;
    if (mean <= 0.0L)
        return -INFINITY;
    if (nb_size <= 0.0L) {
        return -mean + x * logl(mean) - lgammal(x + 1.0L);
    }

    const long double p = nb_size / (nb_size + mean);
    return lgammal(x + nb_size) - lgammal(nb_size) - lgammal(x + 1.0L)
           + nb_size * logl(p) + x * logl(1.0L - p);
}

static long double histogram_smooth_freq(const count_histogram_t *hist, size_t idx)
{
    if (!hist->len)
        return 0.0L;
    if (hist->len == 1)
        return (long double)hist->freqs[0];

    long double total = 2.0L * (long double)hist->freqs[idx];
    long double weight = 2.0L;
    if (idx > 0 && hist->counts[idx - 1] + 1 == hist->counts[idx]) {
        total += (long double)hist->freqs[idx - 1];
        weight += 1.0L;
    }
    if (idx + 1 < hist->len && hist->counts[idx] + 1 == hist->counts[idx + 1]) {
        total += (long double)hist->freqs[idx + 1];
        weight += 1.0L;
    }
    return total / weight;
}

static bool histogram_local_minimum(const count_histogram_t *hist, size_t idx)
{
    if (idx == 0 || idx + 1 >= hist->len)
        return false;
    if (hist->counts[idx - 1] + 1 != hist->counts[idx]
        || hist->counts[idx] + 1 != hist->counts[idx + 1])
        return false;

    const long double left = histogram_smooth_freq(hist, idx - 1);
    const long double mid = histogram_smooth_freq(hist, idx);
    const long double right = histogram_smooth_freq(hist, idx + 1);
    return mid <= left && mid <= right;
}

static bool histogram_local_maximum(const count_histogram_t *hist, size_t idx)
{
    const long double mid = histogram_smooth_freq(hist, idx);
    const long double left = idx > 0 ? histogram_smooth_freq(hist, idx - 1) : -1.0L;
    const long double right = idx + 1 < hist->len ? histogram_smooth_freq(hist, idx + 1) : -1.0L;

    if (idx > 0 && hist->counts[idx - 1] + 1 != hist->counts[idx])
        return false;
    if (idx + 1 < hist->len && hist->counts[idx] + 1 != hist->counts[idx + 1])
        return false;
    return mid >= left && mid >= right;
}

static size_t histogram_best_peak_between(const count_histogram_t *hist, size_t first, size_t last)
{
    size_t best = first;
    long double best_freq = -1.0L;
    for (size_t i = first; i <= last && i < hist->len; ++i) {
        const long double freq = histogram_smooth_freq(hist, i);
        if (freq > best_freq) {
            best_freq = freq;
            best = i;
        }
    }
    return best;
}

static uint32_t histogram_weighted_quantile_count(const count_histogram_t *hist, long double quantile)
{
    if (!hist->len)
        return 0;

    long double total = 0.0L;
    for (size_t i = 0; i < hist->len; ++i)
        total += (long double)hist->counts[i] * (long double)hist->freqs[i];

    if (total <= 0.0L)
        return hist->counts[0];

    const long double target = total * quantile;
    long double cumulative = 0.0L;
    for (size_t i = 0; i < hist->len; ++i) {
        cumulative += (long double)hist->counts[i] * (long double)hist->freqs[i];
        if (cumulative >= target)
            return hist->counts[i];
    }

    return hist->counts[hist->len - 1];
}

static size_t histogram_first_count_at_least(const count_histogram_t *hist, uint32_t count)
{
    for (size_t i = 0; i < hist->len; ++i) {
        if (hist->counts[i] >= count)
            return i;
    }
    return hist->len - 1;
}

static size_t histogram_last_count_at_most(const count_histogram_t *hist, uint32_t count)
{
    for (size_t i = hist->len; i > 0; --i) {
        if (hist->counts[i - 1] <= count)
            return i - 1;
    }
    return 0;
}

static size_t histogram_lowest_smooth_between(const count_histogram_t *hist, size_t first, size_t last)
{
    size_t best = first;
    long double best_freq = histogram_smooth_freq(hist, first);
    for (size_t i = first + 1; i <= last && i < hist->len; ++i) {
        const long double freq = histogram_smooth_freq(hist, i);
        if (freq < best_freq) {
            best_freq = freq;
            best = i;
        }
    }
    return best;
}

static bool select_weighted_anchor_peak(const count_histogram_t *hist, reads_qc_peak_t *peak)
{
    peak->weighted_q25 = histogram_weighted_quantile_count(hist, 0.25L);
    peak->weighted_median = histogram_weighted_quantile_count(hist, 0.50L);
    peak->weighted_q75 = histogram_weighted_quantile_count(hist, 0.75L);

    if (!peak->weighted_median || peak->weighted_q25 > peak->weighted_q75)
        return false;

    size_t first = histogram_first_count_at_least(hist, peak->weighted_q25);
    size_t last = histogram_last_count_at_most(hist, peak->weighted_q75);
    if (first > last)
        return false;

    size_t best = first;
    long double best_freq = -1.0L;
    bool found_local_peak = false;
    for (size_t i = first; i <= last && i < hist->len; ++i) {
        if (!histogram_local_maximum(hist, i))
            continue;
        const long double freq = histogram_smooth_freq(hist, i);
        if (freq > best_freq) {
            best_freq = freq;
            best = i;
            found_local_peak = true;
        }
    }

    if (!found_local_peak)
        best = histogram_best_peak_between(hist, first, last);

    peak->mode_idx = best;
    peak->lower_limit_idx = 0;
    peak->valley_idx = 0;
    peak->has_error_valley = false;
    peak->used_weighted_anchor = true;

    if (best > 1) {
        const size_t valley = histogram_lowest_smooth_between(hist, 0, best - 1);
        if (valley + 1 <= best) {
            peak->valley_idx = valley;
            peak->lower_limit_idx = valley + 1;
            peak->has_error_valley = true;
        }
    }

    return true;
}

static reads_qc_peak_t select_reads_qc_peak(const count_histogram_t *hist)
{
    reads_qc_peak_t peak = {0};
    if (!hist->len)
        return peak;

    peak.mode_idx = histogram_best_peak_between(hist, 0, hist->len - 1);
    peak.lower_limit_idx = 0;

    if (select_weighted_anchor_peak(hist, &peak))
        return peak;

    const long double global_peak_freq = histogram_smooth_freq(hist, peak.mode_idx);
    long double best_score = -1.0L;

    for (size_t valley = 1; valley + 1 < hist->len; ++valley) {
        if (!histogram_local_minimum(hist, valley))
            continue;

        const size_t right_peak = histogram_best_peak_between(hist, valley + 1, hist->len - 1);
        if (right_peak <= valley)
            continue;

        const long double valley_freq = histogram_smooth_freq(hist, valley);
        const long double right_peak_freq = histogram_smooth_freq(hist, right_peak);

        if (right_peak_freq < 25.0L)
            continue;
        if (right_peak_freq < global_peak_freq * 0.001L)
            continue;
        if (right_peak_freq < valley_freq * 1.5L)
            continue;
        if (!histogram_local_maximum(hist, right_peak) && right_peak + 1 < hist->len)
            continue;

        const long double score = right_peak_freq * log1pl((long double)hist->counts[right_peak]);
        if (score > best_score) {
            best_score = score;
            peak.mode_idx = right_peak;
            peak.lower_limit_idx = valley + 1;
            peak.valley_idx = valley;
            peak.has_error_valley = true;
        }
    }

    return peak;
}

static bool histogram_bin_is_nb_like(const count_histogram_t *hist, size_t idx, size_t mode_idx,
                                     long double mean, long double nb_size)
{
    const long double observed_ratio =
        (long double)hist->freqs[idx] / (long double)hist->freqs[mode_idx];
    const long double log_expected_ratio =
        log_count_pmf(hist->counts[idx], mean, nb_size)
        - log_count_pmf(hist->counts[mode_idx], mean, nb_size);

    if (!isfinite((double)log_expected_ratio))
        return false;

    const long double expected_ratio = expl(log_expected_ratio);
    if (expected_ratio < 0.005L && observed_ratio < 0.005L)
        return false;

    const long double tolerance = 3.0L;
    return observed_ratio >= expected_ratio / tolerance
           && observed_ratio <= expected_ratio * tolerance;
}

static reads_qc_range_t from_bins(count_histogram_t hist,reads_qc_smooth_result_t *smooth){
    reads_qc_range_t range={0};
    if (!hist.len) {

        return range;
    }

    const reads_qc_peak_t peak_info = select_reads_qc_peak(&hist);
    debug_print_count_histogram(&hist, &peak_info);
    const size_t mode_idx = peak_info.mode_idx;
    const size_t lower_limit_idx = peak_info.lower_limit_idx;

    const uint64_t peak = hist.freqs[mode_idx];
    const uint64_t min_fit_freq = peak / 20 > 2 ? peak / 20 : 2;

    size_t fit_left = mode_idx;
    while (fit_left > lower_limit_idx
           && hist.counts[fit_left - 1] + 1 == hist.counts[fit_left]
           && hist.freqs[fit_left - 1] >= min_fit_freq) {
        --fit_left;
    }

    size_t fit_right = mode_idx;
    while (fit_right + 1 < hist.len
           && hist.counts[fit_right] + 1 == hist.counts[fit_right + 1]
           && hist.freqs[fit_right + 1] >= min_fit_freq) {
        ++fit_right;
    }

    while (fit_right - fit_left + 1 < 3 && (fit_left > lower_limit_idx || fit_right + 1 < hist.len)) {
        if (fit_left > lower_limit_idx)
            --fit_left;
        if (fit_right + 1 < hist.len)
            ++fit_right;
    }

    uint64_t mass = 0;
    long double mean = 0.0L, variance = 0.0L;
    if (!histogram_weighted_stats(&hist, fit_left, fit_right, &mass, &mean, &variance)) {

        return range;
    }

    const long double nb_size = negative_binomial_size(mean, variance);

    size_t range_left = mode_idx;
    while (range_left > lower_limit_idx && hist.counts[range_left - 1] + 1 == hist.counts[range_left]) {
        if (!histogram_bin_is_nb_like(&hist, range_left - 1, mode_idx, mean, nb_size))
            break;
        --range_left;
    }

    size_t range_right = mode_idx;
    while (range_right + 1 < hist.len && hist.counts[range_right] + 1 == hist.counts[range_right + 1]) {
        if (!histogram_bin_is_nb_like(&hist, range_right + 1, mode_idx, mean, nb_size))
            break;
        ++range_right;
    }

    if (range_left == range_right) {
        range_left = fit_left;
        range_right = fit_right;
    }

    if (peak_info.used_weighted_anchor) {
        const size_t weighted_idx = histogram_first_count_at_least(&hist, peak_info.weighted_median);
        if (weighted_idx < range_left)
            range_left = weighted_idx < lower_limit_idx ? lower_limit_idx : weighted_idx;
        if (weighted_idx > range_right)
            range_right = weighted_idx;
    }

    range.valid = true;
    range.lower = hist.counts[range_left];
    range.upper = hist.counts[range_right];
    range.mode = hist.counts[mode_idx];
    range.mean = mean;
    range.variance = variance;
    range.nb_size = nb_size;

    if (smooth) {
        *smooth = reads_qc_check_smooth(hist.counts, hist.freqs, hist.len,
                                       range.lower, range.upper, mean, nb_size);
        range.valid = smooth->status == QC_SMOOTH_PASS;
    }


    return range;
}


static reads_qc_range_t infer_reads_qc_count_range(const SortedKV_Arrays_t *kv, uint32_t min_count,
                                                  reads_qc_smooth_result_t *smooth)
{
    count_histogram_t h=build_count_histogram(kv,min_count);
    reads_qc_range_t r=from_bins(h,smooth);free_count_histogram(&h);return r;
}
/* One library per helper process; only rare counts above 65535 need a list. */
static uint64_t hf[65536],hn;
static uint32_t *hi;
static size_t ih,cap_hi;
void bin_add(uint32_t n) {
    if(n<2)return;
    ++hn;
    if(n<65536){++hf[n];return;}
    if(ih==cap_hi){
        cap_hi=cap_hi?2*cap_hi:16;
        uint32_t *p=realloc(hi,cap_hi*sizeof(*hi));if(!p)err(2,"high coverage allocation");hi=p;
    }
    hi[ih++]=n;
}
void bin_headers(uint32_t qc[8],uint32_t gh[8]){
    size_t bins=0;for(size_t i=2;i<65536;i++)bins+=hf[i]!=0;
    radix_sort_u32_inplace(hi,ih);
    for(size_t i=0;i<ih;i++)bins+=!i||hi[i]!=hi[i-1];
    count_histogram_t h={.len=bins,.total=hn};
    if(bins){
        h.counts=malloc(bins*sizeof(*h.counts));h.freqs=calloc(bins,sizeof(*h.freqs));
        if(!h.counts||!h.freqs)err(2,"QC bin allocation");
    }
    size_t k=0;
    for(unsigned i=2;i<65536;i++)if(hf[i]){h.counts[k]=i;h.freqs[k++]=hf[i];}
    for(size_t i=0;i<ih;i++){
        if(!i||hi[i]!=hi[i-1])h.counts[k++]=hi[i];
        ++h.freqs[k-1];
    }
    if(k!=bins)abort();
    for(int cond=0;cond<=1;cond++){
        reads_qc_smooth_result_t smooth={0};
        reads_qc_range_t r=from_bins(h,cond?&smooth:NULL);
        uint32_t floor=cond?1:2;
        uint32_t row[]={UINT32_C(0x434e5331),cond?2u:1u,4,90,r.valid?1u:2u,0,
                        r.valid&&r.lower>floor?r.lower:floor,r.valid?r.upper:0};
        memcpy(cond?qc:gh,row,sizeof row);
    }
    free_count_histogram(&h);free(hi);hi=NULL;ih=cap_hi=hn=0;memset(hf,0,sizeof hf);
}

/* The input holds counts of distinct retained keys, not raw read positions. */
static void evidence_range(uint32_t *counts, size_t n, uint32_t header[8], bool conditional)
{
    SortedKV_Arrays_t kv = {.values=counts, .len=n};
    reads_qc_smooth_result_t smooth = {0};
    reads_qc_range_t range = infer_reads_qc_count_range(&kv, 2, conditional ? &smooth : NULL);
    uint32_t floor = conditional ? 1 : 2;
    uint32_t h[8] = {UINT32_C(0x434e5331), conditional ? 2u : 1u, 4, 90,
                     range.valid ? 1u : 2u, 0, range.valid && range.lower > floor ? range.lower : floor,
                     range.valid ? range.upper : 0};
    memcpy(header, h, sizeof h);
}

void collected_qc_header(uint32_t *counts, size_t n, uint32_t header[8])
{
    evidence_range(counts, n, header, true);
}

void global_qc_header(uint32_t *counts, size_t n, uint32_t header[8])
{
    evidence_range(counts, n, header, false);
}
