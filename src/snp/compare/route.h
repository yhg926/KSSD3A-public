#ifndef QC_POPCOUNT_ROUTE_H
#define QC_POPCOUNT_ROUTE_H
#include <string.h>

/* Negative values reject an invalid or unsafe test override. */
static int qc_popcount_route(int built, int supported, const char *mode) {
    if (!mode || !strcmp(mode,"auto")) return !!built && !!supported;
    if (!strcmp(mode,"portable")) return 0;
    if (!strcmp(mode,"popcnt")) return built && supported ? 1 : -1;
    return -2;
}
#endif
