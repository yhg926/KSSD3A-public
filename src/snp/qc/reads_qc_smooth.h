#ifndef READS_QC_SMOOTH_H
#define READS_QC_SMOOTH_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Provisional test policy, not a fitted biological classifier. */
#define READS_QC_SMOOTH_MIN_BINS 8u
#define READS_QC_SMOOTH_MIN_TYPES 1000u
#define READS_QC_SMOOTH_MAX_BINS 100000u
#define READS_QC_SMOOTH_MAX_RAW 0.10
#define READS_QC_SMOOTH_MAX_NOISE 0.10
#define READS_QC_SMOOTH_MAX_EXCESS 0.05
#define READS_QC_SMOOTH_MIN_AGREEMENT 0.80
#define READS_QC_SMOOTH_FRACTION_MIN_OCCURRENCE 3u
#define READS_QC_SMOOTH_MIN_FRACTION 0.05

typedef enum {
    QC_SMOOTH_INVALID = 0,
    QC_SMOOTH_FEW_BINS,
    QC_SMOOTH_FEW_TYPES,
    QC_SMOOTH_NOISY,
    QC_SMOOTH_ROUGH,
    QC_SMOOTH_PASS,
    QC_SMOOTH_POOR_FIT,
    QC_SMOOTH_LOW_FRACTION
} reads_qc_smooth_status_t;

typedef struct {
    reads_qc_smooth_status_t status;
    uint32_t lower, upper, bins;
    uint64_t types;
    double raw, noise, excess;
    uint64_t fraction_total_types;
    double agreement, fraction;
    uint64_t fraction_range_types;
} reads_qc_smooth_result_t;

/* Reuse a sorted sparse histogram and the existing fit. O(n + width) time,
 * constant additional space, no allocation or mutation of the input arrays. */
reads_qc_smooth_result_t reads_qc_check_smooth(
    const uint32_t *counts, const uint64_t *freqs, size_t n,
    uint32_t lower, uint32_t upper, long double mean, long double nb_size);
const char *reads_qc_smooth_reason(reads_qc_smooth_status_t status);

#endif
