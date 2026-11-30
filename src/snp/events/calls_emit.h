#include "../collect/share.h"
#include "../compare/score.c"
static FILE *call_output;
static uint64_t call_key_hash=SHARE_HASH_INIT,call_mask_hash=SHARE_HASH_INIT;
static void call_emit(uint64_t key,uint32_t total,const uint32_t *support,double q[10][4]) {
    uint16_t mask=0;
    for(unsigned p=0;p<10;++p) {
        unsigned base=(key>>(2*p))&3;
        double sum=q[p][0]+q[p][1]+q[p][2]+q[p][3];
        double share=sum>0?q[p][base]/sum:NAN;
        if(UINT64_C(10)*support[p]>=UINT64_C(9)*total ||
           qc_support_score(total,support[p])>.7880124583132228 ||
           (isfinite(share)&&share>.9956494307085474))mask|=1u<<p;
    }
    put(call_output,&mask,2);
    call_key_hash=share_hash(call_key_hash,&key,8);
    call_mask_hash=share_hash(call_mask_hash,&mask,2);
}
static void call_close(const char *prefix,size_t n) {
    if(fclose(call_output))die("call output close");
    uint32_t header[8]={UINT32_C(0x43414c31),1,0,32,22,10,2,1};
    uint64_t tail[3]={n,call_key_hash,call_mask_hash};
    double cuts[2]={.7880124583132228,.9956494307085474};
    FILE *f=out(prefix,".calls_contract");
    put(f,header,32);put(f,tail,24);put(f,cuts,16);
    if(fclose(f))die("call contract close");
}
