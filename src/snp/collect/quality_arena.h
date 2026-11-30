#ifndef SHARED_QUALITY_ARENA_H
#define SHARED_QUALITY_ARENA_H
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#ifndef QUALITY_PAGE_BITS
#define QUALITY_PAGE_BITS 20
#endif
#define QUALITY_PAGE_SIZE ((size_t)1 << QUALITY_PAGE_BITS)
#define QUALITY_REVERSE (UINT64_C(1) << 63)
#define QUALITY_OFFSET_MASK (QUALITY_REVERSE - 1)
_Static_assert(QUALITY_PAGE_BITS >= 5 && QUALITY_PAGE_BITS <= 30, "quality page size");

typedef struct {
    unsigned char **pages;
    size_t page_count, page_capacity;
    uint64_t size;
    size_t span_start, span_end;
    uint64_t span_offset;
    int has_span;
} quality_arena;

static void quality_fail(const char *why) {
    fprintf(stderr, "quality arena: %s\n", why);
    exit(2);
}

static void quality_new_read(quality_arena *a) { a->has_span = 0; }

static void quality_append(quality_arena *a, const unsigned char *q, size_t n) {
    if ((uint64_t)n > QUALITY_OFFSET_MASK - a->size) quality_fail("offset overflow");
    while (n) {
        size_t inside = (size_t)(a->size & (QUALITY_PAGE_SIZE - 1));
        if (!inside) {
            if (a->page_count == a->page_capacity) {
                size_t cap = a->page_capacity ? a->page_capacity * 2 : 16;
                if (cap < a->page_capacity || cap > SIZE_MAX / sizeof(*a->pages))
                    quality_fail("page index overflow");
                void *p = realloc(a->pages, cap * sizeof(*a->pages));
                if (!p) quality_fail("page index allocation");
                a->pages = p; a->page_capacity = cap;
            }
            unsigned char *p = malloc(QUALITY_PAGE_SIZE);
            if (!p) quality_fail("page allocation");
            a->pages[a->page_count++] = p;
        }
        size_t take = QUALITY_PAGE_SIZE - inside;
        if (take > n) take = n;
        memcpy(a->pages[a->page_count - 1] + inside, q, take);
        a->size += take; q += take; n -= take;
    }
}

/* Read windows arrive in order; only newly observed words need a stored span. */
static uint64_t quality_store(quality_arena *a, const char *qualities,
                              size_t length, size_t start, int forward) {
    if (start > length || length - start < 32) quality_fail("window bounds");
    if (a->has_span && start < a->span_start) quality_fail("window order");
    size_t end = start + 32;
    if (a->has_span && start <= a->span_end) {
        if (end > a->span_end)
            quality_append(a, (const unsigned char *)qualities + a->span_end, end - a->span_end);
        if (end > a->span_end) a->span_end = end;
    } else {
        a->span_start = start; a->span_end = end; a->span_offset = a->size;
        quality_append(a, (const unsigned char *)qualities + start, 32);
        a->has_span = 1;
    }
    return (a->span_offset + (start - a->span_start)) | (forward ? 0 : QUALITY_REVERSE);
}

static void quality_load(const quality_arena *a, uint64_t ref, uint8_t out[32]) {
    uint64_t offset = ref & QUALITY_OFFSET_MASK;
    if (offset > a->size || a->size - offset < 32) quality_fail("invalid reference");
    size_t page = (size_t)(offset >> QUALITY_PAGE_BITS);
    size_t inside = (size_t)(offset & (QUALITY_PAGE_SIZE - 1));
    unsigned char split[32];
    const unsigned char *q = a->pages[page] + inside;
    if (inside > QUALITY_PAGE_SIZE - 32) {
        size_t first = QUALITY_PAGE_SIZE - inside;
        memcpy(split, q, first);
        memcpy(split + first, a->pages[page + 1], 32 - first);
        q = split;
    }
    if (ref & QUALITY_REVERSE)
        for (int j = 0; j < 32; ++j) out[j] = (uint8_t)(q[31-j] - 33);
    else
        for (int j = 0; j < 32; ++j) out[j] = (uint8_t)(q[j] - 33);
}

static void quality_destroy(quality_arena *a) {
    for (size_t i = 0; i < a->page_count; ++i) free(a->pages[i]);
    free(a->pages); memset(a, 0, sizeof(*a));
}
#endif
