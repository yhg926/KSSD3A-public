enum { PH_BITS=10, PH_NBUCKET=1<<PH_BITS, PH_BATCH=128, PH_SUFFIX=64-PH_BITS };
#define PH_MASK ((UINT64_C(1)<<PH_SUFFIX)-1)
#define PH_ONE (UINT64_C(1)<<PH_SUFFIX)
#ifndef PH_PROBE
#define PH_PROBE(k) (k)
#endif
#ifndef PH_DISTINCT_CAP
#define PH_DISTINCT_CAP ((uint64_t)PH_MAX_SLOTS*3/4)
#endif
typedef struct {uint64_t *words;size_t size,used;unsigned pending;uint64_t buf[PH_BATCH];} ph_bin;
static ph_bin ph_bins[PH_NBUCKET];
typedef struct {uint64_t key;uint32_t count;} ph_over;
static ph_over *ph_ov;static size_t ph_os,ph_ou;
static uint32_t ph_extra(uint64_t k,int add){
    if(!ph_os || (add&&(ph_ou+1)*4>ph_os*3)){
        if(!add && !ph_os)return 0;
        size_t n=ph_os?ph_os*2:64;ph_over *v=calloc(n,sizeof(*v));if(!v)ph_die("overflow map allocation");
        for(size_t i=0;i<ph_os;i++)if(ph_ov[i].count){
            size_t j=ph_ov[i].key&(n-1);while(v[j].count)j=(j+1)&(n-1);v[j]=ph_ov[i];
        }
        free(ph_ov);ph_ov=v;ph_os=n;
    }
    size_t j=k&(ph_os-1);while(ph_ov[j].count&&ph_ov[j].key!=k)j=(j+1)&(ph_os-1);
    if(add){
        if(!ph_ov[j].count){ph_ov[j].key=k;++ph_ou;}
        if(ph_ov[j].count==UINT32_MAX-(PH_NBUCKET-1))ph_die("phase count overflow");
        ++ph_ov[j].count;
    }
    return ph_ov[j].count;
}
static void ph_bin_grow(ph_bin *b){
    size_t n=b->size?2*b->size:16;if(n>PH_MAX_SLOTS)ph_die("fingerprint per-bucket slot cap exceeded");
    uint64_t *v=calloc(n,sizeof(*v));if(!v)ph_die("packed index allocation");
    for(size_t i=0;i<b->size;i++)if(b->words[i]){
        size_t j=PH_PROBE(b->words[i]&PH_MASK)&(n-1);while(v[j])j=(j+1)&(n-1);v[j]=b->words[i];
    }
    free(b->words);b->words=v;b->size=n;
}
static void ph_flush_bin(ph_bin *b){
    if(!b->pending)return;if(!b->size)ph_bin_grow(b);
    for(unsigned i=0;i<b->pending;i++){
        uint64_t key=b->buf[i],low=key&PH_MASK;size_t j=PH_PROBE(low)&(b->size-1);
        while(b->words[j] && (b->words[j]&PH_MASK)!=low)j=(j+1)&(b->size-1);
        if(!b->words[j]){
            if((b->used+1)*4>b->size*3){ph_bin_grow(b);j=PH_PROBE(low)&(b->size-1);while(b->words[j])j=(j+1)&(b->size-1);}
            if(ph_used>=PH_DISTINCT_CAP)ph_die("fingerprint per-sample distinct-key cap exceeded");
            ++ph_used;++b->used;b->words[j]=low|PH_ONE;
        }else if((b->words[j]>>PH_SUFFIX)==PH_NBUCKET-1)ph_extra(key,1);
        else b->words[j]+=PH_ONE;
    }
    b->pending=0;
}
static void ph_add(uint64_t key){
    ph_bin *b=&ph_bins[key>>PH_SUFFIX];if(ph_observations==UINT64_MAX)ph_die("observation overflow");
    ++ph_observations;b->buf[b->pending++]=key;if(b->pending==PH_BATCH)ph_flush_bin(b);
}
