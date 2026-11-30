#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>

typedef struct { uint64_t hash, index; } entry;
typedef struct { uint64_t child, parent; uint32_t count, parent_count;
    float quality, parent_quality; uint32_t distance, flip; } observation;
_Static_assert(sizeof(observation)==40,"record layout");

static uint64_t hash64(uint64_t x) {
    x+=UINT64_C(0x9e3779b97f4a7c15);
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
static int greater(entry a,entry b) {
    return a.hash>b.hash || (a.hash==b.hash && a.index>b.index);
}
static void down(entry *h,size_t n,size_t i) {
    for(;;) {
        size_t j=2*i+1;
        if(j>=n)break;
        if(j+1<n && greater(h[j+1],h[j]))++j;
        if(!greater(h[j],h[i]))break;
        entry t=h[i];h[i]=h[j];h[j]=t;i=j;
    }
}
static int byindex(const void *a,const void *b) {
    uint64_t x=((const entry*)a)->index,y=((const entry*)b)->index;
    return (x>y)-(x<y);
}
static uint64_t rc(uint64_t x,unsigned n) {
    uint64_t y=0;
    for(unsigned i=0;i<n;i++){y=(y<<2)|((x&3)^3);x>>=2;}
    return y;
}
static unsigned dist(uint64_t a,uint64_t b) {
    uint64_t x=a^b;unsigned n=0;
    for(unsigned i=0;i<10;i++){n+=!!(x&3);x>>=2;}
    return n;
}
static size_t locate(const uint64_t *keys,size_t n,uint64_t ctx) {
    size_t lo=0,hi=n;
    while(lo<hi){size_t m=lo+(hi-lo)/2;if((keys[m]>>20)<ctx)lo=m+1;else hi=m;}
    return lo<n && (keys[lo]>>20)==ctx?lo:n;
}

/* Caller owns output[cap]. Inputs are the existing per-context sorted arrays. */
int probe(const uint64_t *keys,const uint32_t *counts,const float *qualities,
          size_t n,size_t stride,size_t cap,uint64_t seed,
          observation *out,size_t *written) {
    if(!written || !cap || cap>65536 || !stride ||
       (n && (!keys || !counts || !qualities || !out)) || n>SIZE_MAX/stride)return 1;
    *written=0;
    entry *heap=malloc(cap*sizeof(*heap));if(!heap)return 2;
    size_t used=0;
    for(size_t i=0;i<n;i++) {
        uint64_t ctx=keys[i]>>20;
        if(counts[i]<4 || (i && ctx<=(keys[i-1]>>20))) {free(heap);return 3;}
        entry e={hash64(ctx^seed),i};
        if(used<cap) {
            size_t j=used++;heap[j]=e;
            while(j){size_t p=(j-1)/2;if(!greater(heap[j],heap[p]))break;
                entry t=heap[j];heap[j]=heap[p];heap[p]=t;j=p;}
        } else if(greater(heap[0],e)){heap[0]=e;down(heap,used,0);}
    }
    qsort(heap,used,sizeof(*heap),byindex);
    for(size_t k=0;k<used;k++) {
        size_t i=heap[k].index;uint64_t ctx=keys[i]>>20,rev=rc(ctx,22);
        float q=qualities[i*stride];
        if(!isfinite(q)||q<0||q>1||ctx>rev){free(heap);return 4;}
        observation o={i,UINT64_MAX,counts[i],0,q,0,UINT32_MAX,0};
        if(ctx!=rev)for(unsigned pos=0;pos<22;pos++)for(unsigned alt=1;alt<4;alt++) {
            uint64_t c=ctx^((uint64_t)alt<<(2*pos)),r=rc(c,22);
            unsigned flip=r<c;if(r==c)continue;if(flip)c=r;
            size_t p=locate(keys,n,c);
            if(p==n || counts[p]<=counts[i])continue;
            float pq=qualities[p*stride];
            if(!isfinite(pq)||pq<0||pq>1){free(heap);return 4;}
            if(pq<q)continue;
            uint64_t obj=keys[p]&UINT64_C(0xfffff);
            if(flip)obj=rc(obj,10);
            unsigned d=dist(keys[i]&UINT64_C(0xfffff),obj);
            if(d>1)continue;
            if(counts[p]>o.parent_count || (counts[p]==o.parent_count &&
               (p<o.parent || (p==o.parent && flip<o.flip)))) {
                o.parent=p;o.parent_count=counts[p];o.parent_quality=pq;o.distance=d;o.flip=flip;
            }
        }
        out[k]=o;
    }
    free(heap);*written=used;return 0;
}
