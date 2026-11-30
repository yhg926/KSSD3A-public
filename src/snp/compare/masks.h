#include "../collect/share.h"
static uint16_t raw_mask(const sample *s,size_t i) {
    uint16_t mask=0;
    for(unsigned p=0;p<10;++p)
        if(UINT64_C(10)*s->support[10*i+p]>=UINT64_C(9)*s->totals[i])mask|=1u<<p;
    return mask;
}
static uint16_t *mask_load(const sample *s,unsigned fold,int combined) {
    size_t n;unsigned char *meta=read_array(s->prefix,".calls_contract",1,&n);
    if(n!=72)die("call mask contract size");
    uint32_t header[8],expected[8]={UINT32_C(0x43414c31),1,fold,32,22,10,2,1};
    uint64_t tail[3];double cuts[2];memcpy(header,meta,32);memcpy(tail,meta+32,24);memcpy(cuts,meta+56,16);free(meta);
    if(memcmp(header,expected,32)||tail[0]!=s->n||cuts[0]!=.7880124583132228||cuts[1]!=.9956494307085474)
        die("call mask contract mismatch");
    uint16_t *m=read_array(s->prefix,".calls",2,&n);if(n!=s->n)die("call mask size");
    if(share_hash(SHARE_HASH_INIT,s->keys,8*n)!=tail[1]||share_hash(SHARE_HASH_INIT,m,2*n)!=tail[2])die("call mask checksum");
    for(size_t i=0;i<n;++i){uint16_t old=raw_mask(s,i);if((m[i]&~1023u)||(m[i]&old)!=old)die("invalid call mask");if(!combined)m[i]=old;}
    return m;
}
static sample *mask_samples;
static uint16_t **position_masks;
static int callable(const sample *s,size_t i,unsigned p) {
    return (position_masks[s-mask_samples][i]>>p)&1u;
}
static void masked_proposals(sample *s,const pair *pairs,size_t np,unsigned ns) {
    for(unsigned k=0;k<ns;++k)memset(s[k].needed,0,s[k].n);
    for(size_t k=0;k<np;++k){
        sample *a=s+pairs[k].a,*b=s+pairs[k].b;size_t i=0,j=0;
        while(i<a->n&&j<b->n){
            uint64_t ac=a->keys[i]>>20,bc=b->keys[j]>>20;
            if(ac<bc){++i;continue;}if(bc<ac){++j;continue;}
            if(a->keep[i]&&b->keep[j]){
                uint64_t diff=a->keys[i]^b->keys[j];
                for(unsigned p=0;p<10;++p)if(((diff>>(2*p))&3)&&callable(a,i,p)&&callable(b,j,p)){
                    a->needed[i]=b->needed[j]=1;break;
                }
            }
            ++i;++j;
        }
    }
}
