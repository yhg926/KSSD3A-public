#ifndef QUALITY_SHARE_H
#define QUALITY_SHARE_H
#include <stdint.h>
#define SHARE_MAGIC UINT32_C(0x51534831)
#define SHARE_HASH_INIT UINT64_C(14695981039346656037)
static uint64_t share_hash(uint64_t h, const void *data, size_t n) {
    const unsigned char *p = data;
    for (size_t i = 0; i < n; ++i) h = (h ^ p[i]) * UINT64_C(1099511628211);
    return h;
}
#endif
