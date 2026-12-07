#ifndef COMPACT_PHASE_COUNTS_H
#define COMPACT_PHASE_COUNTS_H
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <zlib.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>
#include <assert.h>
#include "../vendor/klib/ksort.h"
static double ph_seconds(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) { perror("clock_gettime"); exit(2); }
    return t.tv_sec + t.tv_nsec * 1e-9;
}

#ifndef PH_MAX_SLOTS
#define PH_MAX_SLOTS (1u << 26)
#endif
#define PH_SEED UINT64_C(0x6130a647b9d52e81)
#define PH_MAGIC UINT64_C(0x314348504453534b)
typedef __uint128_t ph_word;
typedef struct { uint64_t key; uint32_t count, reserved; } ph_entry;
_Static_assert(sizeof(ph_entry) == 16, "phase record ABI");
#define ph_record_key(v) ((v).key)
KRADIX_SORT_INIT(phase_records, ph_entry, ph_record_key, 8)
static uint64_t *ph_keys;
static uint32_t *ph_counts;
static size_t ph_slots, ph_used;
static uint64_t ph_observations;
static ph_word ph_fw, ph_rv;
static unsigned ph_valid, ph_bad, ph_next;
static unsigned char ph_low[63];

static void ph_die(const char *message) {
    fprintf(stderr, "phase: %s\n", message);
    exit(2);
}
static uint64_t ph_mix(uint64_t x) {
    x ^= x >> 30; x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27; x *= UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}
static ph_word ph_reverse(ph_word x) {
    ph_word y = 0;
    for (unsigned i = 0; i < 63; ++i) { y = (y << 2) | ((x & 3) ^ 3); x >>= 2; }
    return y;
}
static uint64_t ph_hash(ph_word x) {
    return ph_mix((uint64_t)x ^ ph_mix((uint64_t)(x >> 64) ^ PH_SEED));
}
static uint64_t ph_canonical_hash(ph_word x) {
    ph_word reverse = ph_reverse(x);
    return ph_hash(x < reverse ? x : reverse);
}
#include "../collect/packed_counts.h"
static void ph_begin(void) { ph_fw = ph_rv = 0; ph_valid = ph_bad = ph_next = 0; }
static void ph_base(int base_value, int quality) {
    if(base_value<0||quality<20){ph_valid=0;ph_fw=ph_rv=0;return;}
    ph_fw = ((ph_fw << 2) | (unsigned)base_value) & (((ph_word)1 << 126) - 1);
    ph_rv = (ph_rv >> 2) | ((ph_word)(base_value ^ 3) << 124);
    if (ph_valid < 63) ++ph_valid;
    if (ph_valid == 63) ph_add(ph_hash(ph_fw < ph_rv ? ph_fw : ph_rv));
}
static int ph_order(const void *a, const void *b) {
    uint64_t x = ((const ph_entry *)a)->key, y = ((const ph_entry *)b)->key;
    return (x > y) - (x < y);
}
static void ph_write(gzFile out, const void *data, size_t bytes) {
    const unsigned char *p = data;
    while (bytes) {
        unsigned n = bytes > (1u << 20) ? (1u << 20) : (unsigned)bytes;
        if (gzwrite(out, p, n) != (int)n) ph_die("index write");
        p += n; bytes -= n;
    }
}
/* Standard concatenated gzip members: the released gzread reader and the
   ordinary gzip utility see exactly the same uncompressed bytes. */
#ifdef PH_LIBDEFLATE
#include <libdeflate.h>
#endif
typedef struct {
    gzFile gz;FILE *raw;size_t avail,used,bound;unsigned char *buf,*dst;
#ifdef PH_LIBDEFLATE
    struct libdeflate_compressor *compressor;
#endif
} ph_writer;
static void ph_drain(ph_writer *w){
    if(!w->used)return;
#ifdef PH_LIBDEFLATE
    size_t z=libdeflate_gzip_compress(w->compressor,w->buf,w->used,w->dst,w->bound);
    if(!z||fwrite(w->dst,1,z,w->raw)!=z)ph_die("gzip member write");
#else
    ph_write(w->gz,w->buf,w->used);
#endif
    w->used=0;
}
static void ph_put(ph_writer *w,const void *data,size_t size){
    const unsigned char *p=data;
    while(size){
        size_t n=size<w->avail-w->used?size:w->avail-w->used;
        memcpy(w->buf+w->used,p,n);p+=n;w->used+=n;size-=n;if(w->used==w->avail)ph_drain(w);
    }
}
static void ph_finish(const char *prefix,unsigned fold){
    size_t n=0,max=0;
    for(size_t i=0;i<PH_NBUCKET;i++){
        ph_bin *b=ph_bins+i;ph_flush_bin(b);n+=b->used;if(b->used>max)max=b->used;
    }
    if(n!=ph_used)ph_die("packed record count");
    ph_entry *items=max?malloc(max*sizeof(*items)):NULL;
    if(max&&!items)ph_die("packed sort allocation");
    size_t len=strlen(prefix)+16;char *p=malloc(len);if(!p)ph_die("path allocation");
    snprintf(p,len,"%s.phase.gz",prefix);int fd=open(p,O_CREAT|O_EXCL|O_WRONLY,0600);free(p);
    if(fd<0)ph_die("phase open");
    ph_writer w={.avail=1u<<20};w.buf=malloc(w.avail);if(!w.buf)ph_die("phase buffer");
#ifdef PH_LIBDEFLATE
    w.compressor=libdeflate_alloc_compressor(1);if(!w.compressor)ph_die("compressor");
    w.bound=libdeflate_gzip_compress_bound(w.compressor,w.avail);w.dst=malloc(w.bound);
    w.raw=fdopen(fd,"wb");if(!w.raw||!w.dst)ph_die("compressed output");
#else
    w.gz=gzdopen(fd,"wb1");if(!w.gz)ph_die("gzip output");gzbuffer(w.gz,1u<<20);
#endif
    uint64_t h[10]={PH_MAGIC,1,PH_SEED,20,63,n,ph_observations,fold,0,0};ph_put(&w,h,sizeof h);
    for(size_t i=0;i<PH_NBUCKET;i++){
        ph_bin *b=ph_bins+i;size_t m=0;
        for(size_t j=0;j<b->size;j++)if(b->words[j]){
            uint64_t word=b->words[j],key=((uint64_t)i<<PH_SUFFIX)|(word&PH_MASK);
            uint32_t count=word>>PH_SUFFIX;if(count==PH_NBUCKET-1)count+=ph_extra(key,0);
            items[m++]=(ph_entry){key,count,0};
        }
        free(b->words);if(m!=b->used)ph_die("packed bin count");
        if(m>1)radix_sort_phase_records(items,items+m);if(m)ph_put(&w,items,m*sizeof(*items));
    }
    ph_drain(&w);
#ifdef PH_LIBDEFLATE
    if(fclose(w.raw))ph_die("phase close");libdeflate_free_compressor(w.compressor);free(w.dst);
#else
    if(gzclose(w.gz)!=Z_OK)ph_die("phase close");
#endif
    free(w.buf);free(items);free(ph_ov);
    fprintf(stderr,"{\"packed_phase_keys\":%zu,\"observations\":%llu,\"overflow_keys\":%zu}\n",n,(unsigned long long)ph_observations,ph_ou);
}

#endif
