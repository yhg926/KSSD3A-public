#ifndef ADAPTIVE_FLANK_COUNTS_H
#define ADAPTIVE_FLANK_COUNTS_H
#include <stdint.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { FW_PAGE=512, FW_BLOCKS=10, FW_INDEX_BITS=30 };
#define FW_INDEX_MASK UINT32_C(0x3fffffff)
typedef struct {
    uint64_t **pages;
    size_t npages;
    uint32_t allocated, available;
    uint64_t live, reused;
} fw_pool;
static fw_pool fw_pools[3];
static uint64_t fw_promotions[2];
static void fw_fail(const char *message){fprintf(stderr,"adaptive flanks: %s\n",message);exit(2);}
static unsigned fw_kind(uint32_t index){return index>>FW_INDEX_BITS;}
static unsigned fw_bits(uint32_t index){return 8u<<fw_kind(index);}
static uint64_t *fw_pointer(uint32_t index){
    unsigned kind=fw_kind(index);uint32_t slot=index&FW_INDEX_MASK;
    if(kind>=3 || !slot || slot>fw_pools[kind].allocated)fw_fail("invalid counter reference");
    --slot;size_t stride=FW_BLOCKS*(8u<<kind);
    return fw_pools[kind].pages[slot/FW_PAGE]+(slot%FW_PAGE)*stride;
}
static uint32_t fw_allocate(unsigned kind){
    if(kind>=3)fw_fail("invalid width");
    fw_pool *pool=&fw_pools[kind];size_t stride=FW_BLOCKS*(8u<<kind);
    uint32_t slot;
    if(pool->available){
        slot=pool->available;
        uint64_t *p=fw_pointer((kind<<FW_INDEX_BITS)|slot);
        if(p[0]>FW_INDEX_MASK)fw_fail("invalid free list");
        pool->available=(uint32_t)p[0];memset(p,0,stride*sizeof(*p));pool->reused++;
    }else{
        if(pool->allocated==FW_INDEX_MASK)fw_fail("counter index capacity");
        if(!(pool->allocated%FW_PAGE)){
            if(pool->npages>=SIZE_MAX/sizeof(*pool->pages)-1)fw_fail("page index overflow");
            void *p=realloc(pool->pages,(pool->npages+1)*sizeof(*pool->pages));if(!p)fw_fail("page index allocation");
            pool->pages=p;pool->pages[pool->npages]=calloc(FW_PAGE*stride,sizeof(uint64_t));
            if(!pool->pages[pool->npages])fw_fail("counter page allocation");
            pool->npages++;
        }
        slot=++pool->allocated;
    }
    pool->live++;return (kind<<FW_INDEX_BITS)|slot;
}
static void fw_release(uint32_t index){
    uint64_t *p=fw_pointer(index);fw_pool *pool=&fw_pools[fw_kind(index)];
    if(!pool->live)fw_fail("counter lifetime underflow");
    p[0]=pool->available;pool->available=index&FW_INDEX_MASK;pool->live--;
}
static uint32_t fw_reserve(uint32_t index,uint64_t support){
    if(support>UINT32_MAX)fw_fail("support overflow");
    unsigned kind=fw_kind(index);(void)fw_pointer(index);
    while(support>((UINT64_C(1)<<(8u<<kind))-1)){
        if(kind>=2)fw_fail("counter width overflow");
        uint32_t next=fw_allocate(kind+1);uint64_t *a=fw_pointer(index),*b=fw_pointer(next);
        unsigned bits=8u<<kind;
        for(unsigned block=0;block<FW_BLOCKS;block++)memcpy(b+block*2*bits,a+block*bits,bits*8);
        fw_release(index);fw_promotions[kind]++;index=next;kind++;
    }
    return index;
}
static void fw_count_mask(uint64_t *p,unsigned width,uint64_t mask,int subtract){
    for(unsigned bit=0;bit<width && mask;bit++){
        uint64_t carry=subtract?(mask&~p[bit]):(mask&p[bit]);p[bit]^=mask;mask=carry;
    }
    if(mask)fw_fail("counter over/underflow");
}
static void fw_accumulate(uint32_t index,const uint64_t masks[2][3],int subtract){
    uint64_t *p=fw_pointer(index);unsigned width=fw_bits(index);
    for(unsigned side=0;side<2;side++){
        uint64_t a=masks[side][0],b=masks[side][1],valid=masks[side][2];
        uint64_t votes[5]={~a&~b&valid,a&~b&valid,~a&b&valid,a&b&valid,valid};
        for(unsigned base=0;base<5;base++)fw_count_mask(p+(side*5+base)*width,width,votes[base],subtract);
    }
}
static void fw_expand(uint32_t index,uint64_t out[2][5][32]){
    uint64_t *p=fw_pointer(index);unsigned bits=fw_bits(index);memset(out,0,FW_BLOCKS*32*8);
    for(unsigned side=0;side<2;side++)for(unsigned base=0;base<5;base++)
        memcpy(out[side][base],p+(side*5+base)*bits,bits*8);
}
static size_t fw_allocated_bytes(void){
    size_t n=0;for(unsigned kind=0;kind<3;kind++)n+=fw_pools[kind].npages*FW_PAGE*FW_BLOCKS*(8u<<kind)*8;return n;
}
static void fw_destroy(void){
    fprintf(stderr,"{\"adaptive_flank_bytes\":%zu,\"live_8bit\":%llu,\"live_16bit\":%llu,\"live_32bit\":%llu,\"promote_8_16\":%llu,\"promote_16_32\":%llu,\"reused_small_slots\":%llu}\n",
        fw_allocated_bytes(),(unsigned long long)fw_pools[0].live,(unsigned long long)fw_pools[1].live,
        (unsigned long long)fw_pools[2].live,(unsigned long long)fw_promotions[0],
        (unsigned long long)fw_promotions[1],(unsigned long long)(fw_pools[0].reused+fw_pools[1].reused));
    for(unsigned kind=0;kind<3;kind++){
        for(size_t j=0;j<fw_pools[kind].npages;j++)free(fw_pools[kind].pages[j]);
        free(fw_pools[kind].pages);memset(&fw_pools[kind],0,sizeof(fw_pool));
    }
    memset(fw_promotions,0,sizeof fw_promotions);
}
#endif
