#ifndef INTERIOR_SUPPORT_H
#define INTERIOR_SUPPORT_H
#include "../../../klib/khash.h"

/* Saturation retains the fixed decision, without growing evidence counters. */
typedef struct {
    double expected, weight, best;
    uint32_t last_read, informative;
} interior_state;
KHASH_MAP_INIT_INT64(interior_ties, interior_state)
static khash_t(interior_ties) *interior_ties;
static long double interior_error[94];
static uint64_t interior_mask;

static uint64_t interior_reverse(uint64_t w) {
    uint64_t r=0;
    for(int j=0;j<32;j++){r=(r<<2)|((w&3)^3);w>>=2;}
    return r;
}
static interior_state *interior_tie(uint64_t word,int create) {
    uint64_t r=interior_reverse(word);if(r<word)word=r;
    if(!interior_ties){
        if(!create)return NULL;
        interior_ties=kh_init(interior_ties);
        if(!interior_ties){fprintf(stderr,"tie allocation\n");exit(2);}
    }
    khiter_t k=kh_get(interior_ties,interior_ties,word);
    if(k==kh_end(interior_ties)){
        if(!create)return NULL;
        int inserted;k=kh_put(interior_ties,interior_ties,word,&inserted);
        if(inserted<0){fprintf(stderr,"tie allocation\n");exit(2);}
        memset(&kh_value(interior_ties,k),0,sizeof(interior_state));
    }
    return &kh_value(interior_ties,k);
}
static void interior_add(interior_state *s,uint32_t read,double expected,
                         int interior,long double errors) {
    if(s->expected<4)s->expected=fmin(4.,s->expected+expected);
    if(s->last_read!=read){
        s->last_read=read;s->best=0;
        if(expected>0&&s->informative<4)++s->informative;
    }
    if(interior&&s->weight<4){
        double w=(double)fminl(1.L,fmaxl(0.L,1.L-errors));
        if(w>s->best){s->weight=fmin(4.,s->weight+w-s->best);s->best=w;}
    }
}
#endif
