#define _POSIX_C_SOURCE 200809L
#include "../vendor/edlib/edlib.h"
#include "short_distance.h"

static EdlibAlignResult short_align(const char *q, int nq, const char *p, int np,
                                   EdlibAlignConfig config) {
    EdlibAlignResult result = {0};
    result.editDistance = -1;
    if (config.mode != EDLIB_MODE_NW || config.task != EDLIB_TASK_DISTANCE ||
        config.additionalEqualitiesLength || config.k < 0 || nq > 32 || np > 32) {
        result.status = EDLIB_STATUS_ERROR;
        return result;
    }
    result.editDistance = short_distance(q, nq, p, np, config.k);
    result.status = result.editDistance == -2 ? EDLIB_STATUS_ERROR : EDLIB_STATUS_OK;
    return result;
}
static void short_free(EdlibAlignResult result) { (void)result; }

/* Keep the frozen search, clip enumeration and tie handling unchanged. */
#define edlibAlign short_align
#define edlibFreeAlignResult short_free
#include "guard_end_neighbors.c"
