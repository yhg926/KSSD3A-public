#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include "../../sketch_rearrange.h"
#include "../../kssdlib_hash.h"
#define hash64 shadow_probe_hash64
#include "probe.c"
#undef hash64
#include "classify.c"

enum { SHADOW_CAP = 2048, PAIR_CAP = 8192 };
typedef struct { uint64_t ctx; uint32_t count, reserved; } pair_record;
typedef struct {
    uint64_t magic, version, fold, input_contexts, paired_contexts;
    uint64_t shadow_contexts, positives, shadow_seed, pair_seed;
    int32_t supported, candidate_local, validated_local, full_evidence;
} capsule_result;
_Static_assert(sizeof(capsule_result) == 88, "routing capsule ABI");
_Static_assert(sizeof(pair_record) == 16, "pair array ABI");

size_t capsule_result_bytes(void) { return sizeof(capsule_result); }
size_t capsule_workspace_bytes(void) {
    return PAIR_CAP * sizeof(entry) + SHADOW_CAP * sizeof(entry);
}
static int pair_ctx_order(const void *a, const void *b) {
    uint64_t x=((const pair_record *)a)->ctx, y=((const pair_record *)b)->ctx;
    return (x>y)-(x<y);
}
static uint64_t capsule_word(uint64_t context) {
    return reverse_reorder_unituple_by_coden_pattern64(context << 20) & generate_coden_pattern64();
}

/* Input arrays are borrowed; outputs are caller-owned bounded buffers. No I/O. */
int make_capsule(const uint64_t *keys, const uint32_t *counts, const float *q,
                 size_t n, size_t stride, unsigned fold, int supported,
                 capsule_result *result, observation *shadow, pair_record *pairs) {
    if (!result || !shadow || !pairs || (n && (!keys || !counts || !q)) ||
        !stride || n > SIZE_MAX / stride / sizeof(float) ||
        (fold != 0 && fold != 4) || (supported != 0 && supported != 1)) return 1;
    *result=(capsule_result){.magic=UINT64_C(0x315043524453534b),.version=1,.fold=fold,
        .input_contexts=n,.shadow_seed=20261129,.pair_seed=20261130,.supported=supported,
        .candidate_local=-1,.validated_local=-1,.full_evidence=fold==0};
    entry *heap=malloc(PAIR_CAP*sizeof(*heap));
    if(!heap)return 2;
    size_t nh=0;
    for(size_t i=0;i<n;i++) {
        uint64_t ctx=keys[i]>>20;
        if(counts[i]<4 || (i && ctx<=keys[i-1]>>20) || ctx>rc(ctx,22) ||
           !isfinite(q[i*stride]) || q[i*stride]<0 || q[i*stride]>1) {free(heap);return 3;}
        int selected=(uint32_t)mix64(capsule_word(ctx)) <= (UINT32_MAX>>4);
        if(fold==4 && !selected) {free(heap);return 4;}
        if(!selected)continue;
        /* Frozen pair probe hashes contexts, not whole words. */
        entry e={mix64(ctx^UINT64_C(20261130)),i};
        if(nh<PAIR_CAP) {
            size_t at=nh++;heap[at]=e;
            while(at){size_t parent=(at-1)/2;if(!greater(heap[at],heap[parent]))break;
                entry tmp=heap[at];heap[at]=heap[parent];heap[parent]=tmp;at=parent;}
        } else if(greater(heap[0],e)) {heap[0]=e;down(heap,nh,0);}
    }
    for(size_t i=0;i<nh;i++)pairs[i]=(pair_record){keys[heap[i].index]>>20,counts[heap[i].index],0};
    qsort(pairs,nh,sizeof(*pairs),pair_ctx_order);free(heap);
    result->paired_contexts=nh;
    if(supported)result->candidate_local=0;
    else if(n>=SHADOW_CAP) {
        size_t written=0;
        int status=probe(keys,counts,q,n,stride,SHADOW_CAP,20261129,shadow,&written);
        if(status)return 10+status;
        if(written!=SHADOW_CAP)return 20;
        result->shadow_contexts=written;
        for(size_t i=0;i<written;i++) {
            if((uint64_t)shadow[i].parent_count >= UINT64_C(32)*shadow[i].count)++result->positives;
            /* Serialize stable keys, not input-array positions. */
            shadow[i].child=keys[shadow[i].child];
            if(shadow[i].parent!=UINT64_MAX)shadow[i].parent=keys[shadow[i].parent];
        }
        result->candidate_local=local_branch(0,(unsigned)result->positives,(unsigned)written);
    }
    if(fold==0)result->validated_local=result->candidate_local;
    return 0;
}
