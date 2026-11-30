#ifndef KSSD_RESEARCH_QC_BRIDGE_H
#define KSSD_RESEARCH_QC_BRIDGE_H
#include <stddef.h>
#include <stdint.h>
void collected_qc_header(uint32_t *counts, size_t n, uint32_t header[8]);
#endif
