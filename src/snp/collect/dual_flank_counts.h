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

/* Each bit lane is an independent position. Multiplication is exact even
   for UINT32_MAX observations: n+4 bits fit both 9*total and 10*votes. */
static void mul_shifts(uint64_t *outp,const uint64_t *p,unsigned n,unsigned a,unsigned b) {
    uint64_t carry=0;
    for(unsigned i=0;i<n+4;i++){
        uint64_t u=(i>=a && i-a<n)?p[i-a]:0,v=(i>=b && i-b<n)?p[i-b]:0;
        uint64_t x=u^v;outp[i]=x^carry;carry=(u&v)|(x&carry);
    }
}
static void emit_flank_side(fl_output *outp,unsigned side,const uint64_t *p,unsigned stride,unsigned n,unsigned observations) {
    const uint64_t *total=p+4*stride;
    uint64_t depth=0,seen=0,mixed=0,has[4]={0},weak[4],strong=0;
    for(unsigned j=2;j<n;j++)depth|=total[j];
    for(unsigned b=0;b<4;b++){
        const uint64_t *a=p+b*stride;
        for(unsigned j=0;j<n;j++)has[b]|=a[j];
        mixed|=seen&has[b]; seen|=has[b];
    }
    mixed&=depth;
    uint64_t unanimous=depth&~mixed,nine[36];
    if(mixed && observations>=10) mul_shifts(nine,total,n,3,0);
    for(unsigned b=0;b<4;b++){
        uint64_t clear=unanimous&has[b], relevant=mixed&has[b];
        weak[b]=clear;strong|=clear;
        if(!relevant)continue;
        const uint64_t *a=p+b*stride;
        uint64_t gt=0;
        for(unsigned j=0;j<=n;j++){
            uint64_t u=j?a[j-1]:0,v=j<n?total[j]:0;
            gt=(u&~v)|(~(u^v)&gt);
        }
        weak[b]|=gt&relevant;
        if(observations>=10 && (gt&relevant)){
            uint64_t ten[36],ge=UINT64_MAX;
            mul_shifts(ten,a,n,3,1);
            for(unsigned j=0;j<n+4;j++)ge=(ten[j]&~nine[j])|(~(ten[j]^nine[j])&ge);
            strong|=ge&relevant;
        }
    }
    uint64_t b0=weak[1]|weak[3],b1=weak[2]|weak[3];
    outp->call[side]=strong;outp->depth[side]=weak[0]|weak[1]|weak[2]|weak[3];
    outp->bases[side][0]=fl_spread(b0)|(fl_spread(b1)<<1);
    outp->bases[side][1]=fl_spread(b0>>32)|(fl_spread(b1>>32)<<1);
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
        if(r->uniform){u_emit(&v,r);put(f,&v,sizeof v);continue;}
        unsigned stride=fw_bits(r->index),n=32-__builtin_clz(r->n);
        if(n>stride) fl_fail("insufficient width");
        const uint64_t *p=fw_pointer(r->index);
        for(unsigned side=0;side<2;side++)
            emit_flank_side(&v,side,p+side*5*stride,stride,n,r->n);
        put(f,&v,sizeof v);
    }
    if(fclose(f))fl_fail("flank output close");
    fprintf(stderr,"{\"flank_abi\":2,\"flank_contexts\":%zu,\"flank_emitted\":%llu,\"flank_counter_bytes\":%zu}\n",
        fl_used,(unsigned long long)fl_emitted,sizeof(fl_count));
    u_destroy();fw_destroy();
    free(fl_rec);free(fl_slots);free(fl_b0);free(fl_b1);free(fl_valid);
}
#endif
