#include "capsule.c"

typedef struct {
    uint64_t n, edges, positive_children, multi_parent_children;
    double sampling_probability, density, score_lower;
    int32_t candidate_local, legacy_candidate;
} density_result;
_Static_assert(sizeof(density_result)==64, "density result ABI");

int density_score(unsigned fold, int supported, uint64_t n, uint64_t edges,
                  uint64_t positives, density_result *out) {
    if(!out || (fold!=0 && fold!=4) || (supported!=0 && supported!=1) ||
       n>2048 || positives>n || edges>66*n || positives>edges)return 1;
    *out=(density_result){.n=n,.edges=edges,.positive_children=positives,
        .sampling_probability=ldexp(1.,-(int)fold),.candidate_local=-1,.legacy_candidate=-1};
    if(supported) {out->candidate_local=out->legacy_candidate=0;return 0;}
    if(n<2048)return 0;
    double e=(double)edges,z=1.96;
    out->density=e/(n*out->sampling_probability);
    out->score_lower=fmax(0.,e+z*z/2-z*sqrt(e+z*z/4))/(n*out->sampling_probability);
    out->legacy_candidate=local_branch(0,(unsigned)positives,(unsigned)n);
    out->candidate_local=fold==0?out->legacy_candidate:out->score_lower>0.01;
    return 0;
}

/* No read I/O or persistent index; qualifying-parent keys fit on the stack. */
int make_density(const uint64_t *keys,const uint32_t *counts,const float *q,
                 size_t n,size_t stride,unsigned fold,int supported,
                 capsule_result *capsule,observation *shadow,pair_record *pairs,
                 uint16_t *per_child,density_result *result) {
    if(!per_child || !result)return 1;
    int status=make_capsule(keys,counts,q,n,stride,fold,supported,capsule,shadow,pairs);
    if(status)return status;
    uint64_t edges=0,positives=0,multiple=0;
    for(size_t i=0;i<capsule->shadow_contexts;i++) {
        observation *child=shadow+i;uint64_t context=child->child>>20;
        uint64_t seen[66];size_t used_parents=0;
        if(context!=rc(context,22))
        for(unsigned pos=0;pos<22;pos++)for(unsigned alt=1;alt<4;alt++) {
            uint64_t ctx=context^((uint64_t)alt<<(2*pos)),rev=rc(ctx,22);
            unsigned flip=rev<ctx;if(rev==ctx)continue;if(flip)ctx=rev;
            size_t p=locate(keys,n,ctx);
            if(p==n || (uint64_t)counts[p]<UINT64_C(32)*child->count ||
               q[p*stride]<child->quality)continue;
            uint64_t obj=keys[p]&UINT64_C(0xfffff);if(flip)obj=rc(obj,10);
            if(dist(child->child&UINT64_C(0xfffff),obj)>1)continue;
            size_t j=0;while(j<used_parents && seen[j]!=ctx)++j;
            if(j==used_parents)seen[used_parents++]=ctx;
        }
        per_child[i]=(uint16_t)used_parents;edges+=used_parents;
        positives+=used_parents!=0;multiple+=used_parents>1;
    }
    if(positives!=capsule->positives)return 30;
    status=density_score(fold,supported,capsule->shadow_contexts,edges,positives,result);
    result->multi_parent_children=multiple;return status;
}
