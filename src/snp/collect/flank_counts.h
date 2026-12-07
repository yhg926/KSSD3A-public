#ifndef FLANK_COUNTS_H
#define FLANK_COUNTS_H
#ifndef MAX_FLANK_CONTEXTS
#define MAX_FLANK_CONTEXTS (1u<<26)
#endif
enum { FL_R=64, FL_BITS=32, FL_PAGE=512 };
typedef uint64_t fl_count[2][5][FL_BITS];
typedef struct {
    uint64_t ctx;uint32_t read,uniform;
    uint64_t first[2][3];
    uint32_t pos, n, index, repeats;
} fl_record;
typedef struct {
    uint64_t ctx;
    uint32_t n, repeats;
    uint64_t bases[2][2], call[2], depth[2];
} fl_output;
_Static_assert(sizeof(fl_output)==80,"flank sidecar layout");
static fl_record *fl_rec;
static uint32_t *fl_slots;
static fl_count **fl_pages;
static size_t fl_used,fl_cap,fl_ns,fl_np,fl_repeated;
static uint64_t *fl_b0,*fl_b1,*fl_valid;
static size_t fl_words,fl_length;
static uint64_t fl_read_id,fl_ties,fl_repeat_reads,fl_emitted;

static void fl_fail(const char *s) { die(s); }
static uint64_t fl_reverse(uint64_t x) {
    x=((x>>1)&UINT64_C(0x5555555555555555))|((x&UINT64_C(0x5555555555555555))<<1);
    x=((x>>2)&UINT64_C(0x3333333333333333))|((x&UINT64_C(0x3333333333333333))<<2);
    x=((x>>4)&UINT64_C(0x0f0f0f0f0f0f0f0f))|((x&UINT64_C(0x0f0f0f0f0f0f0f0f))<<4);
    return __builtin_bswap64(x);
}
static uint64_t fl_slice(const uint64_t *x,int64_t start) {
    if(start<=-64 || start>=(int64_t)fl_length)return 0;
    if(start<0)return x[0]<<(-start);
    size_t i=(size_t)start>>6;unsigned sh=(unsigned)start&63;
    return (x[i]>>sh)|(sh?x[i+1]<<(64-sh):0);
}
static void fl_masks(uint32_t pos,int forward,uint64_t outm[2][3]) {
    uint64_t *arrays[3]={fl_b0,fl_b1,fl_valid};
    for(int side=0;side<2;side++)for(int k=0;k<3;k++)
        outm[side][k]=fl_slice(arrays[k],(int64_t)pos+(side?32:-64));
    if(!forward){
        for(int k=0;k<3;k++){
            uint64_t left=fl_reverse(outm[1][k]),right=fl_reverse(outm[0][k]);
            outm[0][k]=left;outm[1][k]=right;
        }
        for(int side=0;side<2;side++)for(int k=0;k<2;k++)outm[side][k]=~outm[side][k]&outm[side][2];
    }
}
#include "fw_counts.h"
static fl_count *fl_stats(uint32_t index) {
    static fl_count expanded;
    fw_expand(index,expanded);return &expanded;
}
static uint32_t fl_allocate(void) { ++fl_repeated;return fw_allocate(0); }
static void fl_grow(void) {
    if(fl_ns>SIZE_MAX/2/sizeof(uint32_t))fl_fail("flank hash capacity overflow");
    size_t next=fl_ns?2*fl_ns:65536;uint32_t *p=calloc(next,sizeof(*p));if(!p)fl_fail("flank hash allocation");
    for(size_t i=0;i<fl_used;i++){
        size_t at=mix64(fl_rec[i].ctx)&(next-1);while(p[at])at=(at+1)&(next-1);p[at]=(uint32_t)i+1;
    }
    free(fl_slots);fl_slots=p;fl_ns=next;
}
static fl_record *fl_lookup(uint64_t ctx) {
    if(!fl_ns || (fl_used+1)*4>fl_ns*3)fl_grow();
    size_t at=mix64(ctx)&(fl_ns-1);
    while(fl_slots[at]){
        if(fl_rec[fl_slots[at]-1].ctx==ctx)return &fl_rec[fl_slots[at]-1];
        at=(at+1)&(fl_ns-1);
    }
    if(fl_used>=MAX_FLANK_CONTEXTS)fl_fail("flank context cap; result incomplete");
    if(fl_used==fl_cap){
        size_t next=fl_cap?fl_cap*2:65536;if(next>MAX_FLANK_CONTEXTS)next=MAX_FLANK_CONTEXTS;
        void *p=realloc(fl_rec,next*sizeof(*fl_rec));if(!p)fl_fail("flank record allocation");fl_rec=p;fl_cap=next;
    }
    fl_record *r=&fl_rec[fl_used];memset(r,0,sizeof(*r));r->ctx=ctx;fl_slots[at]=(uint32_t)++fl_used;return r;
}
static void fl_begin(const char *seq,size_t length) {
    if(length>(1u<<24))fl_fail("flank read length cap");
    if(fl_read_id==UINT64_MAX)fl_fail("flank read index overflow");++fl_read_id;fl_length=length;
    size_t n=(length+63)/64+1;
    if(n>fl_words){
        void *p=realloc(fl_b0,n*8);if(!p)fl_fail("read bits allocation");fl_b0=p;
        p=realloc(fl_b1,n*8);if(!p)fl_fail("read bits allocation");fl_b1=p;
        p=realloc(fl_valid,n*8);if(!p)fl_fail("read bits allocation");fl_valid=p;fl_words=n;
    }
    memset(fl_b0,0,n*8);memset(fl_b1,0,n*8);memset(fl_valid,0,n*8);
    for(size_t i=0;i<length;i++){
        int b=base((unsigned char)seq[i]);if(b<0)continue;uint64_t m=UINT64_C(1)<<(i&63);size_t k=i>>6;
        fl_valid[k]|=m;if(b&1)fl_b0[k]|=m;if(b&2)fl_b1[k]|=m;
    }
}
static uint64_t fl_spread(uint64_t);
/* While votes are unanimous at each position, a depth and one allele suffice.
   A new allele expands the exact state once. Read-local rollback is still exact. */
#include "uniform_pool.h"
static uint64_t u_promoted,u_emitted;
static void u_vote(uint32_t ix,const uint64_t m[2][3],int subtract){
    unsigned width=uc_bits(ix);uint64_t *p=uc_pointer(ix);
    for(unsigned side=0;side<2;side++)
        fw_count_mask(p+side*width,width,m[side][2],subtract);
}
static void u_expand(fl_record *r){
    unsigned kind=uc_kind(r->index),width=uc_bits(r->index);
    uint64_t *in=uc_pointer(r->index);
    uint32_t dst=fw_allocate(kind);uint64_t *p=fw_pointer(dst);
    for(unsigned s=0;s<2;s++){
        uint64_t a=r->first[s][0],b=r->first[s][1];
        uint64_t allele[]={~a&~b,a&~b,~a&b,a&b,UINT64_MAX};
        for(unsigned j=0;j<5;j++)for(unsigned k=0;k<width;k++)
            p[(5*s+j)*width+k]=in[s*width+k]&allele[j];
    }
    uc_release(r->index);r->index=dst;r->uniform=0;++u_promoted;
}
static void u_add(fl_record *r,const uint64_t m[2][3]){
    if(!r->index){r->index=uc_allocate(0);r->uniform=1;++fl_repeated;u_vote(r->index,r->first,0);}
    if(r->uniform){
        uint64_t conflict=0;
        for(unsigned s=0;s<2;s++){
            uint64_t *ref=r->first[s],old=ref[2],valid=m[s][2];
            conflict|=old&valid&((ref[0]^m[s][0])|(ref[1]^m[s][1]));
            uint64_t novel=valid&~old;
            ref[0]=(ref[0]&~novel)|(m[s][0]&novel);
            ref[1]=(ref[1]&~novel)|(m[s][1]&novel);
            ref[2]|=valid;
        }
        if(!conflict){
            r->index=uc_reserve(r->index,(uint64_t)r->n+1);u_vote(r->index,m,0);return;
        }
        u_expand(r);
    }
    r->index=fw_reserve(r->index,(uint64_t)r->n+1);fw_accumulate(r->index,m,0);
}
static void u_emit(fl_output *v,const fl_record *r){
    unsigned w=uc_bits(r->index);const uint64_t *p=uc_pointer(r->index);
    for(unsigned s=0;s<2;s++){
        uint64_t mask=0;for(unsigned j=2;j<w;j++)mask|=p[s*w+j];
        uint64_t a=r->first[s][0]&mask,b=r->first[s][1]&mask;
        v->call[s]=v->depth[s]=mask;
        v->bases[s][0]=fl_spread(a)|(fl_spread(b)<<1);
        v->bases[s][1]=fl_spread(a>>32)|(fl_spread(b>>32)<<1);
    }
    ++u_emitted;
}
static void u_destroy(void){
    uint64_t bytes=0;for(unsigned k=0;k<4;k++){
        bytes+=uc_pools[k].npages*UC_PAGE*UC_BLOCKS*(4u<<k)*8;
        for(size_t j=0;j<uc_pools[k].npages;j++)free(uc_pools[k].pages[j]);
        free(uc_pools[k].pages);
    }
    fprintf(stderr,"{\"uniform_pool_bytes\":%llu,\"expanded_mixed\":%llu,\"emitted_uniform\":%llu}\n",
            (unsigned long long)bytes,(unsigned long long)u_promoted,(unsigned long long)u_emitted);
}

static void fl_vote_record(fl_record *r,uint32_t pos,int forward) {
    uint64_t masks[2][3];
    if(r->read==fl_read_id){
        if(r->pos&UINT32_C(0x80000000))return;
        fl_masks(r->pos&UINT32_C(0x3fffffff),!!(r->pos&UINT32_C(0x40000000)),masks);
        if(!r->n)fl_fail("flank rollback count invariant");
        if(r->index){if(r->uniform)u_vote(r->index,masks,1);else fw_accumulate(r->index,masks,1);}
        --r->n;r->pos|=UINT32_C(0x80000000);
        if(r->repeats==UINT32_MAX)fl_fail("flank repeat count overflow");++r->repeats;++fl_repeat_reads;return;
    }
    r->read=fl_read_id;r->pos=pos|(forward?UINT32_C(0x40000000):0);fl_masks(pos,forward,masks);
    if(r->n==UINT32_MAX)fl_fail("flank read support overflow");
    if(!r->index && r->n==0)memcpy(r->first,masks,sizeof masks);
    else u_add(r,masks);
    ++r->n;
}
static void fl_observe(uint64_t ctx,uint32_t pos,int forward,int tie) {
    if(tie){++fl_ties;return;}
    fl_vote_record(fl_lookup(ctx),pos,forward);
}
static void fl_add_shift(uint64_t outp[36],const uint64_t in[32],int shift) {
    uint64_t carry=0;
    for(int i=0;i<36;i++){
        uint64_t b=(i>=shift && i-shift<32)?in[i-shift]:0,a=outp[i];
        outp[i]=a^b^carry;carry=(a&b)|(a&carry)|(b&carry);
    }
    if(carry)fl_fail("flank widened arithmetic overflow");
}
static uint64_t fl_agreement(const uint64_t allele[32],const uint64_t total[32]) {
    uint64_t a[36]={0},b[36]={0},equal=UINT64_MAX,greater=0;
    fl_add_shift(a,allele,3);fl_add_shift(a,allele,1);
    fl_add_shift(b,total,3);fl_add_shift(b,total,0);
    for(int i=35;i>=0;i--){greater|=equal&a[i]&~b[i];equal&=~(a[i]^b[i]);}
    return greater|equal;
}
static uint64_t fl_spread(uint64_t x) {
    x&=UINT64_C(0xffffffff);x=(x|(x<<16))&UINT64_C(0x0000ffff0000ffff);
    x=(x|(x<<8))&UINT64_C(0x00ff00ff00ff00ff);x=(x|(x<<4))&UINT64_C(0x0f0f0f0f0f0f0f0f);
    x=(x|(x<<2))&UINT64_C(0x3333333333333333);return (x|(x<<1))&UINT64_C(0x5555555555555555);
}
static int fl_cmp(const void *a,const void *b) {
    uint64_t x=((const fl_record*)a)->ctx,y=((const fl_record*)b)->ctx;return(x>y)-(x<y);
}
static void fl_finish(const char *prefix,unsigned fold) {
    if(fl_used)qsort(fl_rec,fl_used,sizeof(*fl_rec),fl_cmp);
    for(size_t i=0;i<fl_used;i++)if(fl_rec[i].n>=4)++fl_emitted;
    FILE *f=out(prefix,".flanks");uint64_t header[8]={UINT64_C(0x314b4c464453534b),1,fold,64,fl_emitted,sizeof(fl_output),4,90};
    put(f,header,sizeof header);
    for(size_t i=0;i<fl_used;i++){
        fl_record *r=&fl_rec[i];if(r->n<4)continue;if(!r->index)fl_fail("missing flank counters");
        fl_output v={0};v.ctx=r->ctx;v.n=r->n;v.repeats=r->repeats;fl_count *p=fl_stats(r->index);
        for(int side=0;side<2;side++){
            uint64_t depth=0,bit0=0,bit1=0,called=0;
            for(int k=2;k<32;k++)depth|=(*p)[side][4][k];v.depth[side]=depth;
            for(int b=0;b<4;b++){
                uint64_t ok=depth&fl_agreement((*p)[side][b],(*p)[side][4]);
                if(called&ok)fl_fail("ambiguous flank consensus invariant");called|=ok;
                if(b&1)bit0|=ok;if(b&2)bit1|=ok;
            }
            v.call[side]=called;
            v.bases[side][0]=fl_spread(bit0)|(fl_spread(bit1)<<1);
            v.bases[side][1]=fl_spread(bit0>>32)|(fl_spread(bit1>>32)<<1);
        }
        put(f,&v,sizeof v);
    }
    if(fclose(f))fl_fail("flank output close");
    fprintf(stderr,"{\"flank_contexts\":%zu,\"flank_repeated_contexts\":%zu,\"flank_emitted\":%llu,\"flank_ties\":%llu,\"flank_repeat_reads\":%llu,\"flank_record_bytes\":%zu,\"flank_counter_bytes\":%zu}\n",
        fl_used,fl_repeated,(unsigned long long)fl_emitted,(unsigned long long)fl_ties,(unsigned long long)fl_repeat_reads,sizeof(fl_record),sizeof(fl_count));
    fw_destroy();free(fl_rec);free(fl_slots);free(fl_b0);free(fl_b1);free(fl_valid);
}
#endif
