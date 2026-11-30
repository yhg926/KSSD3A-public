#ifndef UNIFIED_EMIT_H
#define UNIFIED_EMIT_H
#include "../global/sketch_consensus.h"
void global_qc_header(uint32_t *, size_t, uint32_t[8]);
static FILE *global_files[3];
static uint64_t *global_keys;
static uint32_t *global_counts;
static size_t global_capacity, global_kept;

static void global_begin(const char *prefix, const uint32_t h[8]) {
    FILE *f=out(prefix,".global.coverage");put(f,h,32);
    if(fclose(f))die("global header close");
    global_files[0]=out(prefix,".global.keys");
    global_files[1]=out(prefix,".global.abundance");
    global_files[2]=out(prefix,".global.consensus");
}
static void global_emit(size_t first,size_t last,uint32_t lower,uint32_t upper) {
    size_t chosen=first, passing=0;
    for(size_t i=first;i<last;i++)if(rec[i].n>=lower){chosen=i;passing++;}
    if(passing!=1 || (upper && rec[chosen].n>upper))return;
    size_t n=last-first;
    if(n>global_capacity) {
        if(n>SIZE_MAX/sizeof(uint64_t))die("global context allocation overflow");
        free(global_keys);free(global_counts);
        global_keys=malloc(n*sizeof(*global_keys));
        global_counts=malloc(n*sizeof(*global_counts));
        if(!global_keys || !global_counts)die("global context allocation");
        global_capacity=n;
    }
    for(size_t i=0;i<n;i++){global_keys[i]=rec[first+i].key;global_counts[i]=rec[first+i].n;}
    uint32_t word=consensus_word(global_keys,global_counts,n);
    put(global_files[0],&rec[chosen].key,8);
    put(global_files[1],&rec[chosen].n,4);
    put(global_files[2],&word,4);global_kept++;
}
static void global_close(void) {
    for(unsigned i=0;i<3;i++)if(fclose(global_files[i]))die("global array close");
    free(global_keys);free(global_counts);
    fprintf(stderr,"{\"global_retained_keys\":%zu,\"unified_read_passes\":1}\n",global_kept);
}
#endif
