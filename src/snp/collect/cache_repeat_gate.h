/* A negative lookup proves the context occurred only once. Hash collisions
   can retain unnecessary keys, never discard observations of a repeated key. */
#include <sys/stat.h>
#ifndef CACHE_REPEAT_MIN_BYTES
#define CACHE_REPEAT_MIN_BYTES (UINT64_C(256)<<20)
#endif
enum { RG_BITS=31 };
static uint64_t *rg_twice[2];
static inline size_t rg_index(uint64_t h,unsigned j){
    return (h>>(32*j)) & ((UINT64_C(1)<<RG_BITS)-1);
}
static inline int rg_possible(uint64_t h){
    if(!rg_twice[0])return 1;
    for(unsigned j=0;j<2;j++){
        size_t k=rg_index(h,j);
        if(!(rg_twice[j][k>>6]&(UINT64_C(1)<<(k&63))))return 0;
    }
    return 1;
}
static void prepare_repeat_gate(int argc,char **argv,uint64_t mask,uint32_t cutoff){
    uint64_t bytes=0;struct stat st;
    for(int i=3;i<argc;i++){
        if(stat(argv[i],&st)||!S_ISREG(st.st_mode))return;
        bytes+=st.st_size;
    }
    if(bytes<CACHE_REPEAT_MIN_BYTES)return;
    size_t words=(size_t)1<<(RG_BITS-6);
    uint64_t *seen[2];
    for(unsigned j=0;j<2;j++){
        seen[j]=calloc(words,8);rg_twice[j]=calloc(words,8);
        if(!seen[j]||!rg_twice[j])die("cache repeat gate allocation");
    }
    for(int i=3;i<argc;i++){
        gzFile f=gzopen(argv[i],"rb");if(!f)die("cache repeat gate input");
        gzbuffer(f,4u<<20);kseq_t *r=kseq_init(f);if(!r)die("cache repeat gate reader");
        int status;
        while((status=kseq_read(r))>=0){
            uint64_t fw=0,rv=0;unsigned valid=0;
            for(size_t p=0;p<r->seq.l;p++){
                int b=base(r->seq.s[p]);if(b<0){fw=rv=valid=0;continue;}
                fw=fw<<2|b;rv=rv>>2|(uint64_t)(b^3)<<62;
                if(valid<32 && ++valid<32)continue;
                uint64_t x=fw&mask,y=rv&mask,h=mix64(x<y?x:y);
                if((uint32_t)h>cutoff)continue;
                for(unsigned j=0;j<2;j++){
                    size_t k=rg_index(h,j);uint64_t bit=UINT64_C(1)<<(k&63);
                    if(seen[j][k>>6]&bit)rg_twice[j][k>>6]|=bit;
                    else seen[j][k>>6]|=bit;
                }
            }
        }
        int ze;gzerror(f,&ze);if(status!=-1||(ze!=Z_OK&&ze!=Z_STREAM_END))die("invalid cache repeat gate input");
        kseq_destroy(r);if(gzclose(f)!=Z_OK)die("cache repeat gate close");
    }
    for(unsigned j=0;j<2;j++)free(seen[j]);
}
