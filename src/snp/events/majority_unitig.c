/* Keep the already-validated packing and strict-path baseline unchanged. */
#define unitigs strict_unitigs
#include "unitig.c"
#undef unitigs

static uint32_t member_weight(const uint64_t *keys,const uint32_t *totals,
                             const uint32_t *support,size_t n,uint64_t w) {
    uint64_t mask=context_mask();
    if((w&mask)==(reverse_word(w)&mask))return 0;
    uint64_t key=word_key(w);size_t lo=0,hi=n;
    while(lo<hi){size_t mid=lo+(hi-lo)/2;if(keys[mid]<key)lo=mid+1;else hi=mid;}
    if(lo==n||keys[lo]!=key||totals[lo]<4)return 0;
    for(int j=0;j<10;j++)if((uint64_t)support[10*lo+j]*2<=totals[lo])return 0;
    return totals[lo];
}

/* At most four extensions; uint64 sums cannot overflow with uint32 weights. */
static int majority_edge(const uint64_t *keys,const uint32_t *totals,
                         const uint32_t *support,size_t n,uint64_t w,
                         int backward,uint64_t *chosen) {
    uint64_t sum=0,best=0,pick=0;
    for(unsigned b=0;b<4;b++){
        uint64_t v=backward?(w>>2)|((uint64_t)b<<62):(w<<2)|b;
        uint64_t weight=member_weight(keys,totals,support,n,v);
        sum+=weight;
        if(weight>best){best=weight;pick=v;}
    }
    if(!sum)return 0;
    if(2*best<=sum)return -1;
    *chosen=pick;return 1;
}

void unitigs(const uint64_t *keys,const uint32_t *totals,const uint32_t *support,size_t n,
             const uint64_t *query,size_t nq,uint64_t *paths,uint8_t *lengths,uint8_t *states) {
    memset(paths,0,nq*2*STRIDE*sizeof(*paths));
    for(size_t q=0;q<nq;q++)for(int side=0;side<2;side++){
        size_t ix=2*q+(size_t)side;uint64_t *path=paths+ix*STRIDE;
        uint64_t w=key_word(query[q]);if(side==0)w=reverse_word(w);
        lengths[ix]=0;states[ix]=1;path[0]=w;
        if(!member_weight(keys,totals,support,n,w))continue;
        states[ix]=0;
        for(int step=1;step<=STEPS;step++){
            uint64_t next=0,previous=0;
            int status=majority_edge(keys,totals,support,n,w,0,&next);
            if(status!=1){states[ix]=(uint8_t)(status?3:2);break;}
            if(majority_edge(keys,totals,support,n,next,1,&previous)!=1||previous!=w){
                states[ix]=4;break;
            }
            int cycle=0;
            for(int j=0;j<step;j++)if(path[j]==next){cycle=1;break;}
            if(cycle){states[ix]=5;break;}
            path[step]=next;lengths[ix]=(uint8_t)step;w=next;
        }
    }
}
