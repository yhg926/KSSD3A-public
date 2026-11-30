#include <stdint.h>
#include <stddef.h>
#include <string.h>

enum { STEPS=96, STRIDE=97 };
/* Status: 0 complete, 1 missing start, 2 dead end, 3 outgoing branch,
 * 4 incoming branch, 5 cycle. Paths hold oriented ordinary 32-base words. */
uint64_t reverse_word(uint64_t w) {
    uint64_t out=0;
    for(int i=0;i<32;i++){out=(out<<2)|((w&3)^3);w>>=2;}
    return out;
}
static uint64_t context_mask(void) {
    uint64_t mask=0;
    for(int j=0;j<32;j++)if(j%3!=2)mask|=UINT64_C(3)<<(2*(31-j));
    return mask;
}
uint64_t word_key(uint64_t word) {
    uint64_t rev=reverse_word(word),mask=context_mask(),w=(word&mask)<(rev&mask)?word:rev,key=0;
    for(int j=0;j<32;j++){
        unsigned shift=j%3==2?(unsigned)(2*((29-j)/3)):(unsigned)(20+4*((31-j)/3)+(j%3==0?2:0));
        key|=((w>>(2*(31-j)))&3)<<shift;
    }
    return key;
}
uint64_t key_word(uint64_t key) {
    uint64_t word=0;
    for(int j=0;j<32;j++){
        unsigned shift=j%3==2?(unsigned)(2*((29-j)/3)):(unsigned)(20+4*((31-j)/3)+(j%3==0?2:0));
        word=(word<<2)|((key>>shift)&3);
    }
    return word;
}
static int member(const uint64_t *keys,const uint32_t *totals,const uint32_t *support,size_t n,uint64_t w) {
    uint64_t mask=context_mask();
    if((w&mask)==(reverse_word(w)&mask))return 0;
    uint64_t key=word_key(w);size_t lo=0,hi=n;
    while(lo<hi){size_t mid=lo+(hi-lo)/2;if(keys[mid]<key)lo=mid+1;else hi=mid;}
    if(lo==n || keys[lo]!=key || totals[lo]<4)return 0;
    for(int j=0;j<10;j++)if((uint64_t)support[10*lo+j]*2<=totals[lo])return 0;
    return 1;
}
void unitigs(const uint64_t *keys,const uint32_t *totals,const uint32_t *support,size_t n,
             const uint64_t *query,size_t nq,uint64_t *paths,uint8_t *lengths,uint8_t *states) {
    memset(paths,0,nq*2*STRIDE*sizeof(*paths));
    for(size_t q=0;q<nq;q++)for(int side=0;side<2;side++){
        size_t ix=2*q+(size_t)side;uint64_t *path=paths+ix*STRIDE;
        uint64_t w=key_word(query[q]);if(side==0)w=reverse_word(w);
        lengths[ix]=0;states[ix]=1;path[0]=w;
        if(!member(keys,totals,support,n,w))continue;
        states[ix]=0;
        for(int step=1;step<=STEPS;step++){
            uint64_t next=0;int count=0;
            for(unsigned b=0;b<4;b++){
                uint64_t v=(w<<2)|b;
                if(member(keys,totals,support,n,v)){next=v;++count;}
            }
            if(count!=1){states[ix]=(uint8_t)(count?3:2);break;}
            count=0;
            for(unsigned b=0;b<4;b++)if(member(keys,totals,support,n,(next>>2)|((uint64_t)b<<62)))++count;
            if(count!=1){states[ix]=4;break;}
            int cycle=0;
            for(int j=0;j<step;j++)if(path[j]==next){cycle=1;break;}
            if(cycle){states[ix]=5;break;}
            path[step]=next;lengths[ix]=(uint8_t)step;w=next;
        }
    }
}
