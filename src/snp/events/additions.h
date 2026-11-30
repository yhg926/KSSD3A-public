#include "../../sketch_rearrange.h"
#include "../compare/masks.h"
int overlap_support(size_t,const uint64_t*,const uint64_t*,const uint8_t*,uint8_t*);

static void extra_queries(sample *a,sample *b) {
    size_t i=0,j=0;
    while(i<a->n&&j<b->n) {
        uint64_t ac=a->keys[i]>>20,bc=b->keys[j]>>20;
        if(ac<bc){++i;continue;}if(bc<ac){++j;continue;}
        if(a->keep[i]&&b->keep[j]) {
            uint64_t diff=a->keys[i]^b->keys[j];
            for(unsigned p=0;p<10;++p)if(((diff>>(2*p))&3)&&callable(a,i,p)&&callable(b,j,p))
                a->needed[i]=b->needed[j]=1;
        }
        ++i;++j;
    }
}

static void added_counts(const sample *a,const sample *b,const uint8_t *ea,const uint8_t *eb,
                         const uint8_t *qa,const uint8_t *qb,uint64_t counts[3]) {
    size_t n=0,capacity=1024,i=0,j=0;
    uint64_t *wa=alloc(capacity,8),*wb=alloc(capacity,8);
    uint8_t *pos=alloc(capacity,1),*old=alloc(capacity,1);
    memset(counts,0,3*sizeof(*counts));
    while(i<a->n&&j<b->n) {
        uint64_t ac=a->keys[i]>>20,bc=b->keys[j]>>20;
        if(ac<bc){++i;continue;}if(bc<ac){++j;continue;}
        if(a->keep[i]&&b->keep[j]&&qa[i]&&qb[j]) {
            uint64_t diff=a->keys[i]^b->keys[j];
            for(unsigned p=0;p<10;++p)if(((diff>>(2*p))&3)&&callable(a,i,p)&&callable(b,j,p)) {
                if(ea[i]==2||eb[j]==2)die("added candidate endpoint not evaluated");
                if(!ea[i]||!eb[j])continue;
                if(n==100000)die("overlap event cap");
                if(n==capacity) {
                    size_t next=capacity*2;if(next>100000)next=100000;
                    void *v=realloc(wa,next*8);if(!v)die("overlap allocation");wa=v;
                    v=realloc(wb,next*8);if(!v)die("overlap allocation");wb=v;
                    v=realloc(pos,next);if(!v)die("overlap allocation");pos=v;
                    v=realloc(old,next);if(!v)die("overlap allocation");old=v;capacity=next;
                }
                wa[n]=reverse_reorder_unituple_by_coden_pattern64(a->keys[i]);
                wb[n]=reverse_reorder_unituple_by_coden_pattern64(b->keys[j]);pos[n]=29-3*p;
                old[n]=((raw_mask(a,i)&raw_mask(b,j))>>p)&1u;
                ++n;
            }
        }
        ++i;++j;
    }
    uint8_t *supported=alloc(n,1);
    if(overlap_support(n,wa,wb,pos,supported))die("overlap support kernel");
    for(size_t k=0;k<n;++k) {
        counts[0]+=old[k];counts[1]+=!old[k];counts[2]+=!old[k]&&supported[k];
    }
    free(wa);free(wb);free(pos);free(old);free(supported);
}
