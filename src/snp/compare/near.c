#include <stdint.h>
#include <stdlib.h>
#include <limits.h>

typedef struct {
    uint64_t word;
    uint32_t seed;
    uint32_t id;
    uint8_t reverse;
} entry;

static uint64_t reverse_word(uint64_t w) {
    uint64_t out = 0;
    for (int j = 0; j < 32; ++j) {
        out = (out << 2) | ((w & 3) ^ 3);
        w >>= 2;
    }
    return out;
}

static unsigned distance(uint64_t a, uint64_t b) {
    uint64_t v = a ^ b;
    return (unsigned)__builtin_popcountll((v | (v >> 1)) & UINT64_C(0x5555555555555555));
}

static uint32_t seed_value(uint64_t w, unsigned block) {
    if (block == 0) return (uint32_t)((w >> 42) & UINT64_C(0x3fffff));
    if (block == 1) return (uint32_t)((w >> 20) & UINT64_C(0x3fffff));
    return (uint32_t)(w & UINT64_C(0xfffff));
}

static int compare(const void *a, const void *b) {
    const entry *x = a, *y = b;
    if (x->seed != y->seed) return x->seed < y->seed ? -1 : 1;
    if (x->id != y->id) return x->id < y->id ? -1 : 1;
    return (int)x->reverse - (int)y->reverse;
}

static size_t lower_bound(const entry *p, size_t n, uint32_t seed) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + (hi-lo)/2;
        if (p[mid].seed < seed) lo = mid+1;
        else hi = mid;
    }
    return lo;
}

/* Outputs are -1 absent or -2 tied. Repeated seed hits never create a tie. */
int nearest(const uint64_t *query, size_t nq, const uint64_t *ref, size_t nr,
            int64_t *best, uint8_t *dist, uint8_t *orientation,
            uint64_t cap, uint64_t *hits) {
    if (nr > UINT32_MAX || nr > SIZE_MAX/(2*sizeof(entry))) return 1;
    entry *index = nr ? malloc(2*nr*sizeof(entry)) : NULL;
    int64_t *selected = nq ? malloc(nq*sizeof(int64_t)) : NULL;
    uint64_t *selected_word = nq ? malloc(nq*sizeof(uint64_t)) : NULL;
    if ((nr && !index) || (nq && (!selected || !selected_word))) {
        free(index); free(selected); free(selected_word); return 2;
    }
    for (size_t i=0;i<nq;++i) {
        best[i]=selected[i]=-1; dist[i]=3; orientation[i]=0; selected_word[i]=0;
    }
    *hits=0;
    for (unsigned block=0;block<3;++block) {
        size_t n=0;
        for (size_t i=0;i<nr;++i) {
            uint64_t w=ref[i], rc=reverse_word(w);
            index[n++] = (entry){w,seed_value(w,block),(uint32_t)i,0};
            if (rc!=w) index[n++] = (entry){rc,seed_value(rc,block),(uint32_t)i,1};
        }
        if (n) qsort(index,n,sizeof(entry),compare);
        for (size_t i=0;i<nq;++i) {
            uint32_t seed=seed_value(query[i],block);
            for (size_t j=lower_bound(index,n,seed);j<n && index[j].seed==seed;++j) {
                if (++*hits > cap) {
                    free(index); free(selected); free(selected_word); return 3;
                }
                unsigned d=distance(query[i],index[j].word);
                if (d > 2) continue;
                if (d < dist[i]) {
                    dist[i]=(uint8_t)d;best[i]=selected[i]=index[j].id;
                    selected_word[i]=index[j].word;orientation[i]=index[j].reverse;
                } else if (d==dist[i] &&
                           (selected[i]!=(int64_t)index[j].id || selected_word[i]!=index[j].word)) {
                    best[i]=-2;
                }
            }
        }
    }
    free(index);free(selected);free(selected_word);
    return 0;
}
