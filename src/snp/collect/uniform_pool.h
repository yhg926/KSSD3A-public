enum { UC_PAGE=512, UC_BLOCKS=2, UC_INDEX_BITS=30 };
#define UC_INDEX_MASK UINT32_C(0x3fffffff)
typedef struct {
    uint64_t **pages;
    size_t npages;
    uint32_t allocated, available;
    uint64_t live, reused;
} uc_pool;
static uc_pool uc_pools[4];
static uint64_t uc_promotions[3];
static void uc_fail(const char *message){fprintf(stderr,"adaptive flanks: %s\n",message);exit(2);}
static unsigned uc_kind(uint32_t index){return index>>UC_INDEX_BITS;}
static unsigned uc_bits(uint32_t index){return 4u<<uc_kind(index);}
static uint64_t *uc_pointer(uint32_t index){
    unsigned kind=uc_kind(index);uint32_t slot=index&UC_INDEX_MASK;
    if(kind>=4 || !slot || slot>uc_pools[kind].allocated)uc_fail("invalid counter reference");
    --slot;size_t stride=UC_BLOCKS*(4u<<kind);
    return uc_pools[kind].pages[slot/UC_PAGE]+(slot%UC_PAGE)*stride;
}
static uint32_t uc_allocate(unsigned kind){
    if(kind>=4)uc_fail("invalid width");
    uc_pool *pool=&uc_pools[kind];size_t stride=UC_BLOCKS*(4u<<kind);
    uint32_t slot;
    if(pool->available){
        slot=pool->available;
        uint64_t *p=uc_pointer((kind<<UC_INDEX_BITS)|slot);
        if(p[0]>UC_INDEX_MASK)uc_fail("invalid free list");
        pool->available=(uint32_t)p[0];memset(p,0,stride*sizeof(*p));pool->reused++;
    }else{
        if(pool->allocated==UC_INDEX_MASK)uc_fail("counter index capacity");
        if(!(pool->allocated%UC_PAGE)){
            if(pool->npages>=SIZE_MAX/sizeof(*pool->pages)-1)uc_fail("page index overflow");
            void *p=realloc(pool->pages,(pool->npages+1)*sizeof(*pool->pages));if(!p)uc_fail("page index allocation");
            pool->pages=p;pool->pages[pool->npages]=calloc(UC_PAGE*stride,sizeof(uint64_t));
            if(!pool->pages[pool->npages])uc_fail("counter page allocation");
            pool->npages++;
        }
        slot=++pool->allocated;
    }
    pool->live++;return (kind<<UC_INDEX_BITS)|slot;
}
static void uc_release(uint32_t index){
    uint64_t *p=uc_pointer(index);uc_pool *pool=&uc_pools[uc_kind(index)];
    if(!pool->live)uc_fail("counter lifetime underflow");
    p[0]=pool->available;pool->available=index&UC_INDEX_MASK;pool->live--;
}
static uint32_t uc_reserve(uint32_t index,uint64_t support){
    if(support>UINT32_MAX)uc_fail("support overflow");
    unsigned kind=uc_kind(index);(void)uc_pointer(index);
    while(support>((UINT64_C(1)<<(4u<<kind))-1)){
        if(kind>=3)uc_fail("counter width overflow");
        uint32_t next=uc_allocate(kind+1);uint64_t *a=uc_pointer(index),*b=uc_pointer(next);
        unsigned bits=4u<<kind;
        for(unsigned block=0;block<UC_BLOCKS;block++)memcpy(b+block*2*bits,a+block*bits,bits*8);
        uc_release(index);uc_promotions[kind]++;index=next;kind++;
    }
    return index;
}
