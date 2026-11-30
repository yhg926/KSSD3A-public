#include "density.c"

/* The sample cap is not a requirement to ignore a smaller complete sketch. */
int make_density_census(const uint64_t *keys,const uint32_t *counts,const float *q,
                       size_t n,size_t stride,unsigned fold,int supported,
                       capsule_result *capsule,observation *shadow,pair_record *pairs,
                       uint16_t *per_child,density_result *result) {
    if(!n || n>=SHADOW_CAP || supported)
        return make_density(keys,counts,q,n,stride,fold,supported,capsule,shadow,pairs,per_child,result);
    if(!per_child || !result)return 1;
    int status=make_capsule(keys,counts,q,n,stride,fold,supported,capsule,shadow,pairs);
    if(status)return status;
    size_t written=0;
    status=probe(keys,counts,q,n,stride,SHADOW_CAP,20261129,shadow,&written);
    if(status)return 10+status;
    if(written!=n)return 20;
    capsule->shadow_contexts=n;
    uint64_t edges=0,positives=0,multiple=0;
    for(size_t i=0;i<n;i++) {
        observation *child=shadow+i;
        child->child=keys[child->child];
        if(child->parent!=UINT64_MAX)child->parent=keys[child->parent];
        uint64_t context=child->child>>20,seen[66];size_t used_parents=0;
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
        if((uint64_t)child->parent_count>=UINT64_C(32)*child->count)++capsule->positives;
    }
    if(positives!=capsule->positives)return 30;
    double probability=ldexp(1.,-(int)fold),e=(double)edges,z=1.96;
    double lower=fmax(0.,e+z*z/2-z*sqrt(e+z*z/4))/(n*probability);
    int legacy=local_branch(0,(unsigned)positives,(unsigned)n);
    *result=(density_result){.n=n,.edges=edges,.positive_children=positives,
        .multi_parent_children=multiple,.sampling_probability=probability,
        .density=e/(n*probability),.score_lower=lower,
        .candidate_local=fold==0?legacy:lower>0.01,.legacy_candidate=legacy};
    capsule->candidate_local=legacy;
    capsule->validated_local=fold==0?legacy:-1;
    return 0;
}
