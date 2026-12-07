#define ph_die die
#define PH_MAX_SLOTS ((size_t)1<<28)
/* The direct table uses eight bytes per slot, not a full evidence record.
   Its own bound can exceed the complete collector's 2^27-key ceiling. */
#define PH_DISTINCT_CAP ((size_t)1<<29)
#define PH_PROBE(k) mix64(k)
static size_t ph_used;
static uint64_t ph_observations;
#include "packed_counts.h"
static size_t get_bucket(size_t index){
    ph_bin *b=ph_bins+index;
    rec=b->used?malloc(b->used*sizeof(*rec)):NULL;
    if(b->used&&!rec)die("packed scratch");
    size_t m=0;
    for(size_t j=0;j<b->size;j++)if(b->words[j]){
        uint64_t w=b->words[j],k=(index<<PH_SUFFIX)|(w&PH_MASK);
        uint32_t n=w>>PH_SUFFIX;if(n==PH_NBUCKET-1)n+=ph_extra(k,0);
        rec[m++]=(qrec){k,n};
    }
    if(m!=b->used)die("bucket invariant");free(b->words);return m;
}
/* For a QC-supported sample the release never consults the quality shadow:
   the only needed routing state is its deterministic smallest-hash probe. */
typedef struct {uint64_t hash,ctx;uint32_t count;} qprobe;
static qprobe top[PAIR_CAP];static size_t ntop;
static inline void offer_probe(uint64_t ctx,uint32_t count,unsigned fold){
    uint64_t h=mix64(ctx^UINT64_C(20261130));
    if(ntop==PAIR_CAP && h>=top[0].hash)return;
    if(!fold && (uint32_t)mix64(capsule_word(ctx))>(UINT32_MAX>>4))return;
    qprobe x={h,ctx,count};size_t i=0;
    if(ntop<PAIR_CAP){
        i=ntop++;while(i){size_t p=(i-1)/2;if(top[p].hash>=h)break;top[i]=top[p];i=p;}
    }else{
        for(;;){size_t j=2*i+1;if(j>=ntop)break;
            if(j+1<ntop && top[j+1].hash>top[j].hash)++j;
            if(top[j].hash<=h)break;top[i]=top[j];i=j;}
    }
    top[i]=x;
}
