#ifndef DUAL_FLANK_COUNTS_H
#define DUAL_FLANK_COUNTS_H
#define fl_finish fl_finish_strict_unused
#include "flank_counts.h"
#undef fl_finish

/* Widen before doubling: a uint32_t occurrence count must never wrap. */
static uint64_t fl_majority(const uint64_t allele[32],const uint64_t total[32]) {
    uint64_t twice[36]={0},equal=UINT64_MAX,greater=0;
    fl_add_shift(twice,allele,1);
    for(int i=35;i>=0;i--) {
        uint64_t b=i<32?total[i]:0;
        greater|=equal&twice[i]&~b;
        equal&=~(twice[i]^b);
    }
    return greater;
}

static void fl_finish(const char *prefix,unsigned fold) {
    if(fl_used)qsort(fl_rec,fl_used,sizeof(*fl_rec),fl_cmp);
    for(size_t i=0;i<fl_used;i++)if(fl_rec[i].n>=4)++fl_emitted;
    FILE *f=out(prefix,".flanks");
    uint64_t header[8]={UINT64_C(0x314b4c464453534b),2,fold,64,fl_emitted,sizeof(fl_output),4,90};
    put(f,header,sizeof header);
    for(size_t i=0;i<fl_used;i++) {
        fl_record *r=&fl_rec[i];
        if(r->n<4)continue;
        if(!r->index)fl_fail("missing flank counters");
        fl_output v={0};v.ctx=r->ctx;v.n=r->n;v.repeats=r->repeats;
        fl_count *p=fl_stats(r->index);
        for(int side=0;side<2;side++) {
            uint64_t depth=0,bit0=0,bit1=0,strong=0,majority=0;
            for(int k=2;k<32;k++)depth|=(*p)[side][4][k];
            for(int b=0;b<4;b++) {
                uint64_t high=depth&fl_agreement((*p)[side][b],(*p)[side][4]);
                uint64_t weak=depth&fl_majority((*p)[side][b],(*p)[side][4]);
                if((high&~weak)||(majority&weak)||(strong&high))fl_fail("dual consensus invariant");
                strong|=high;majority|=weak;
                if(b&1)bit0|=weak;
                if(b&2)bit1|=weak;
            }
            v.call[side]=strong;
            v.depth[side]=majority; /* ABI2: identity mask, not the old depth mask. */
            v.bases[side][0]=fl_spread(bit0)|(fl_spread(bit1)<<1);
            v.bases[side][1]=fl_spread(bit0>>32)|(fl_spread(bit1>>32)<<1);
        }
        put(f,&v,sizeof v);
    }
    if(fclose(f))fl_fail("flank output close");
    fprintf(stderr,"{\"flank_abi\":2,\"flank_contexts\":%zu,\"flank_emitted\":%llu,\"flank_counter_bytes\":%zu}\n",
        fl_used,(unsigned long long)fl_emitted,sizeof(fl_count));
    fw_destroy();
    free(fl_rec);free(fl_slots);free(fl_b0);free(fl_b1);free(fl_valid);
}
#endif
