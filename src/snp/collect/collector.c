#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <time.h>
#include <zlib.h>
#include "../../../klib/kseq.h"
#include "../../sketch_rearrange.h"
#include "../../kssdlib_hash.h"
#include "qc_bridge.h"
#include "interior_support.h"
#include "quality_arena.h"
#include "../vendor/klib/ksort.h"
KSEQ_INIT(gzFile, gzread)
enum { NS=11, PAGE_BITS=16, PAGE_SIZE=1<<PAGE_BITS };
#ifndef MAX_KEYS
#ifdef SNP_CACHE_COUNTS
/* Compact statistics, without interior state. Grow only as keys arrive. */
#define MAX_KEYS (1u<<28)
#else
#define MAX_KEYS (1u<<27)
#endif
#endif
typedef struct { uint64_t key; uint32_t n, ix; uint64_t qref; uint32_t first_read, starts_flag; } record;
_Static_assert(sizeof(record)==32,"compact record layout");
#define record_key(r) ((r).key)
KRADIX_SORT_INIT(collector, record, record_key, 8)
static quality_arena qualities;
typedef struct { double value[NS]; interior_state interior; } statistics;
static record *rec;
static uint32_t *slots;
static unsigned output_fold;
static double (**compact_pages)[NS];
static statistics **pages;
static size_t used, capacity, nslots, repeated, page_count;
static double pc[94], odds[94];
static void die(const char *s) { fprintf(stderr,"%s\n",s);exit(2); }
static int base(unsigned char c) {
    switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}
}
static statistics *stat_record(uint32_t ix) { return &pages[(ix-1)>>PAGE_BITS][(ix-1)&(PAGE_SIZE-1)]; }
static double *stats(uint32_t ix) { return output_fold==4 ? compact_pages[(ix-1)>>PAGE_BITS][(ix-1)&(PAGE_SIZE-1)] : stat_record(ix)->value; }
static interior_state first_interior(const record *r) {
    interior_state s={0};
    uint32_t starts=r->starts_flag&UINT32_C(0x7fffffff);
    double expected=starts>130?(double)(starts-130)/(double)starts:0.;
    long double errors=0;
    uint8_t q[32];quality_load(&qualities,r->qref,q);
    for(int j=0;j<32;j++)errors+=interior_error[q[j]];
    interior_add(&s,r->first_read,expected,r->starts_flag>>31,errors);
    return s;
}
static uint32_t allocate_stats(void) {
    if(repeated>=UINT32_MAX)die("statistics index overflow");
    if(!(repeated&(PAGE_SIZE-1))) {
        if(output_fold==4){
            void *p=realloc(compact_pages,(page_count+1)*sizeof(*compact_pages));if(!p)die("page index allocation");
            compact_pages=p;compact_pages[page_count]=calloc(PAGE_SIZE,sizeof(**compact_pages));
            if(!compact_pages[page_count])die("compact statistics allocation");
            ++page_count;return (uint32_t)++repeated;
        }
        void *p=realloc(pages,(page_count+1)*sizeof(*pages));if(!p)die("page index allocation");pages=p;
        pages[page_count]=calloc(PAGE_SIZE,sizeof(statistics));if(!pages[page_count])die("statistics allocation");
        ++page_count;
    }
    return (uint32_t)++repeated;
}
static void accumulate(double *s,const uint8_t *q) {
    double a=1;
    for(int j=0;j<32;j++)if(j%3!=2)a*=pc[q[j]];
    s[0]+=(float)a;
    for(int j=0;j<10;j++) {
        /* Keep per-observation rounding stable across scalar/SIMD optimization. */
        volatile float contribution=(float)(a*odds[q[29-3*j]]);
        s[1+j]+=contribution;
    }
}
static void resize_table(void) {
    size_t next=nslots?nslots*2:65536;
    uint32_t *p=calloc(next,sizeof(*p));if(!p)die("hash allocation");
    for(size_t i=0;i<used;i++) {
        size_t k=mix64(rec[i].key)&(next-1);
        while(p[k])k=(k+1)&(next-1);
        p[k]=(uint32_t)i+1;
    }
    free(slots);slots=p;nslots=next;
}
static record *lookup(uint64_t key) {
    if(!nslots || (used+1)*4>nslots*3)resize_table();
    size_t k=mix64(key)&(nslots-1);
    while(slots[k]){
        if(rec[slots[k]-1].key==key)return &rec[slots[k]-1];
        k=(k+1)&(nslots-1);
    }
    if(used==capacity){
        if(capacity>=MAX_KEYS)die("distinct-key limit");
        capacity=capacity?capacity*2:65536;
        if(capacity>MAX_KEYS)capacity=MAX_KEYS;
        void *p=realloc(rec,capacity*sizeof(*rec));if(!p)die("record allocation");rec=p;
    }
    record *r=&rec[used];memset(r,0,sizeof(*r));r->key=key;
    slots[k]=(uint32_t)(++used);return r;
}
static int cmp(const void *a,const void *b) {
    uint64_t x=((const record*)a)->key,y=((const record*)b)->key;
    return (x>y)-(x<y);
}
static FILE *out(const char *prefix,const char *ext) {
    size_t n=strlen(prefix)+strlen(ext)+1;char *p=malloc(n);if(!p)die("path allocation");
    snprintf(p,n,"%s%s",prefix,ext);FILE *f=fopen(p,"wbx");free(p);if(!f)die("output open (refusing overwrite)");return f;
}
static void put(FILE *f,const void *p,size_t n) {if(fwrite(p,1,n,f)!=n)die("output write");}

#include "../events/calls_emit.h"

static void emit(size_t first,size_t last,uint64_t total,FILE **files) {
    uint64_t nb[10][4]={{0}},major=0,runner=0;
    double qb[10][4]={{0}},h=0;
    for(size_t i=first;i<last;i++) {
        record *r=&rec[i];uint64_t n=r->n;
        if(n>=major){runner=major;major=n;}else if(n>runner)runner=n;
        double one[NS]={0},*s=one;
        if(n==1){uint8_t q[32];quality_load(&qualities,r->qref,q);accumulate(one,q);}
        else s=stats(r->ix);
        /* Preserve the old raw-sidecar float rounding before context sums. */
        h+=(double)(float)s[0];
        for(int j=0;j<10;j++) {
            unsigned b=(unsigned)((r->key>>(2*j))&3);
            nb[j][b]+=n;qb[j][b]+=(double)(float)s[1+j];
        }
    }
    if(total>UINT32_MAX)die("context occurrence overflow");
    uint64_t key=(rec[first].key>>20)<<20;
    uint32_t t=(uint32_t)total,support[10];
    for(int j=0;j<10;j++) {
        unsigned pick=0;
        for(unsigned b=1;b<4;b++)if(qb[j][b]>qb[j][pick])pick=b;
        if(qb[j][pick]<=0){pick=0;for(unsigned b=1;b<4;b++)if(nb[j][b]>nb[j][pick])pick=b;}
        key|=(uint64_t)pick<<(2*j);support[j]=(uint32_t)nb[j][pick];
    }
    if(output_fold==0)call_emit(key,t,support,qb);
    float selector[3]={(float)((double)major/total),(float)((double)runner/total),(float)(h/total)};
    put(files[0],&key,sizeof(key));put(files[1],&t,sizeof(t));
    put(files[2],support,sizeof(support));put(files[3],selector,sizeof(selector));
    if(output_fold==4)return;
    /* A consensus object need not have occurred as a complete word. */
    interior_state zero={0},*e=&zero;
    uint64_t word=reverse_reorder_unituple_by_coden_pattern64(key);
    uint64_t reverse=interior_reverse(word);
    if((word&interior_mask)==(reverse&interior_mask)){
        interior_state *tie=interior_tie(word,0);if(tie)e=tie;
    }else{
        for(size_t i=first;i<last;i++)if(rec[i].key==key){
            if(rec[i].n==1){zero=first_interior(&rec[i]);e=&zero;}
            else e=&stat_record(rec[i].ix)->interior;
            break;
        }
    }
    uint32_t state=(e->expected<4||e->informative<4)?2:(e->weight>=4?1:0);
    put(files[4],&e->expected,8);put(files[4],&e->weight,8);
    put(files[4],&e->informative,4);put(files[4],&state,4);
}

#include "unified_emit.h"
#include "dual_flank_counts.h"
#include "../events/phase_counts.h"
#ifdef SNP_CACHE_COUNTS
#include "cache_repeat_gate.h"
#endif
void collected_route(const char *, unsigned);
void collected_cache_route(const char *, unsigned);
#if defined(SNP_DEFER_PHASE) && !defined(SNP_PHASE_ONLY)
#include <sys/stat.h>
static int can_replay(int argc, char **argv) {
    struct stat st;
    for(int i=3;i<argc;i++)
        if(stat(argv[i], &st) || !S_ISREG(st.st_mode))return 0;
    return 1;
}
/* Saturated counts are upper bounds: hash collisions retain extra work,
   never discard a context that could reach four independent reads. */
#define GATE_MASK ((1u << 27) - 1)
static uint8_t *fl_gate;
static void prepare_gate(int argc,char **argv,uint64_t mask) {
    fl_gate=calloc((size_t)GATE_MASK+1,1);
    if(!fl_gate)die("flank prescreen allocation");
    for(int arg=3;arg<argc;arg++){
        gzFile f=gzopen(argv[arg],"rb");if(!f)die("prescreen input open");
        gzbuffer(f,4u<<20);
        kseq_t *seq=kseq_init(f);if(!seq)die("prescreen reader allocation");
        int st;
        while((st=kseq_read(seq))>=0){
            uint64_t fw=0,rv=0;unsigned valid=0;
            for(size_t i=0;i<seq->seq.l;i++){
                int b=base(seq->seq.s[i]);
                if(b<0){fw=rv=valid=0;continue;}
                fw=fw<<2|(unsigned)b;rv=rv>>2|(uint64_t)(b^3)<<62;
                if(valid<32&&++valid<32)continue;
                uint64_t a=fw&mask,c=rv&mask;
                if(a!=c){
                    uint8_t *v=fl_gate+(mix64(a<c?a:c)&GATE_MASK);
                    if(*v<4)++*v;
                }
            }
        }
        int ze;gzerror(f,&ze);if(st!=-1||(ze!=Z_OK&&ze!=Z_STREAM_END))die("prescreen invalid FASTQ");
        kseq_destroy(seq);if(gzclose(f)!=Z_OK)die("prescreen close");
    }
}
#endif
int main(int argc,char **argv) {
    if(argc<4){fprintf(stderr,"usage: consensus_features fold prefix reads.fastq.gz [mates...]\n");return 64;}
    char *end;long fold=strtol(argv[1],&end,10);if(end==argv[1]||*end||fold<0||fold>24)return 64;
    if(fold!=0 && fold!=4)return 64;
#if defined(SNP_PHASE_ONLY) || defined(SNP_CACHE_COUNTS)
    output_fold=4; /* Suppress local-only fields; actual sampling still uses fold. */
#else
    output_fold=(unsigned)fold;
#endif
    if(NUM_CODENS!=11)die("requires frozen 32-base pattern");
    uint32_t endian=1;if(*(uint8_t*)&endian!=1)die("requires little endian output");
    uint64_t mask=generate_coden_pattern64();uint32_t filter=UINT32_MAX>>fold;
    interior_mask=mask;
    for(int q=0;q<94;q++) {
        double e=pow(10.,-q/10.);pc[q]=1-e;e=fmin(.75,fmax(1e-6,e));odds[q]=log(3*(1-e)/e);
        interior_error[q]=powl(10.L,-(long double)q/10.L);
    }
    uint64_t reads=0,bases=0,windows=0,sampled=0;
#ifdef SNP_CACHE_COUNTS
    prepare_repeat_gate(argc,argv,mask,filter);
#endif
#if defined(SNP_DEFER_PHASE) && !defined(SNP_PHASE_ONLY)
    if(!fold && can_replay(argc,argv))prepare_gate(argc,argv,mask);
#endif
    for(int arg=3;arg<argc;arg++) {
        gzFile f=gzopen(argv[arg],"rb");if(!f)die("input open");gzbuffer(f,4u<<20);
        kseq_t *seq=kseq_init(f);if(!seq)die("reader allocation");int status;
        while((status=kseq_read(seq))>=0){
            if(seq->qual.l!=seq->seq.l)die("FASTQ quality required");
            quality_new_read(&qualities);
#ifndef SNP_CACHE_COUNTS
            fl_begin(seq->seq.s,seq->seq.l);
#endif
            ph_begin();
            ++reads;bases+=seq->seq.l;uint64_t fw=0,rv=0;unsigned valid=0;
            if(reads>UINT32_MAX)die("interior read-record counter overflow");
            size_t starts=seq->seq.l>=32?seq->seq.l-31:0;
            if(starts>UINT32_C(0x7fffffff))die("interior read length overflow");
            double expected=starts>130?(double)(starts-130)/(double)starts:0.;
            long double errors=0;
            for(size_t pos=0;pos<seq->seq.l;pos++){
                int qvalue=(unsigned char)seq->qual.s[pos]-33;
                if(qvalue<0||qvalue>93)die("invalid Phred+33");
                if(!output_fold)errors+=interior_error[qvalue];
                if(!output_fold && pos>=32)errors-=interior_error[(unsigned char)seq->qual.s[pos-32]-33];
                int b=base((unsigned char)seq->seq.s[pos]);

#if !defined(SNP_DEFER_PHASE) && !defined(SNP_CACHE_COUNTS)
    ph_base(b,qvalue);
#endif
                if(b<0){fw=rv=0;valid=0;continue;}
                fw=(fw<<2)|(unsigned)b;rv=(rv>>2)|((uint64_t)(b^3)<<62);
                if(valid<32&&++valid<32)continue;
                ++windows;int forward=(fw&mask)<(rv&mask);uint64_t canonical=forward?fw:rv;
                uint64_t context_hash=mix64(canonical&mask);
                if((uint32_t)context_hash>filter)continue;
                ++sampled;
#ifdef SNP_CACHE_COUNTS
                if(!rg_possible(context_hash))continue;
#endif
#if defined(SNP_DEFER_PHASE) && !defined(SNP_PHASE_ONLY)
                if (!fl_gate || (fw&mask)==(rv&mask) || fl_gate[mix64(canonical&mask)&GATE_MASK]>=4)
#endif
#ifndef SNP_CACHE_COUNTS
                fl_observe(reorder_unituple_by_coden_pattern64(canonical)>>20,
                    (uint32_t)(pos-31),forward,(fw&mask)==(rv&mask));
#endif
                record *r=lookup(reorder_unituple_by_coden_pattern64(canonical));
                if(r->n==UINT32_MAX)die("abundance overflow");
                int is_interior=pos-31>64&&seq->seq.l-pos-1>64;
                if(!r->n){
                    r->qref=quality_store(&qualities,seq->qual.s,seq->qual.l,pos-31,forward);
                    r->first_read=(uint32_t)reads;
                    r->starts_flag=(uint32_t)starts|((uint32_t)is_interior<<31);
                }
                else {
                    if(r->n==1){
                        uint8_t q[32];quality_load(&qualities,r->qref,q);
                        r->ix=allocate_stats();accumulate(stats(r->ix),q);
                        if(!output_fold)stat_record(r->ix)->interior=first_interior(r);
                    }
                    uint8_t qs[32];
                    for(int j=0;j<32;j++)qs[j]=(uint8_t)((unsigned char)seq->qual.s[pos-31+(forward?j:31-j)]-33);
                    accumulate(stats(r->ix),qs);
                }
                ++r->n;
                if(output_fold)continue;
                if((fw&mask)==(rv&mask))
                    interior_add(interior_tie(canonical,1),(uint32_t)reads,expected,is_interior,errors);
                else if(r->n>1)
                    interior_add(&stat_record(r->ix)->interior,(uint32_t)reads,expected,is_interior,errors);
            }
        }
        int ze;gzerror(f,&ze);if(status!=-1||(ze!=Z_OK&&ze!=Z_STREAM_END))die("invalid/truncated FASTQ");
        kseq_destroy(seq);if(gzclose(f)!=Z_OK)die("input close");
    }
    free(slots);
#ifdef SNP_CACHE_COUNTS
    free(rg_twice[0]);free(rg_twice[1]);
#endif
#if defined(SNP_DEFER_PHASE) && !defined(SNP_PHASE_ONLY)
    free(fl_gate);
#endif
    struct timespec t0,t1;clock_gettime(CLOCK_MONOTONIC,&t0);
    if(used>1)radix_sort_collector(rec,rec+used);
    clock_gettime(CLOCK_MONOTONIC,&t1);
    fprintf(stderr,"{\"sort_seconds\":%.9f,\"sort_records\":%zu,\"radix\":1,\"quality_bytes\":%llu,\"quality_allocated_bytes\":%llu}\n",
        (t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),used,
        (unsigned long long)qualities.size,(unsigned long long)qualities.page_count*QUALITY_PAGE_SIZE);
    /* Range fitting needs repeated-object counts, not a second read scan. */
    if(repeated>SIZE_MAX/sizeof(uint32_t))die("QC count allocation overflow");
    uint32_t *counts=repeated?malloc(repeated*sizeof(*counts)):NULL;
    if(repeated&&!counts)die("QC count allocation");
    size_t nr=0;
    for(size_t i=0;i<used;i++)if(rec[i].n>=2)counts[nr++]=rec[i].n;
    if(nr!=repeated)die("QC repeated count mismatch");
    uint32_t header[8];collected_qc_header(counts,nr,header);
    uint32_t global_header[8];global_qc_header(counts,nr,global_header);free(counts);
    global_begin(argv[2],global_header);
    FILE *qc=out(argv[2],".coverage");put(qc,header,sizeof header);
    if(fclose(qc))die("coverage output close");
    if(output_fold==0)call_output=out(argv[2],".calls");
    FILE *files[5]={out(argv[2],".keys"),out(argv[2],".totals"),out(argv[2],".support"),out(argv[2],".selector"),output_fold==0?out(argv[2],".interior"):NULL};
    size_t emitted=0,contexts=0;
    for(size_t first=0;first<used;){
        size_t last=first;uint64_t total=0,ctx=rec[first].key>>20;
        while(last<used&&(rec[last].key>>20)==ctx)total+=rec[last++].n;
        global_emit(first,last,global_header[6],global_header[7]);
        if(total>=4){emit(first,last,total,files);++contexts;emitted+=last-first;}
        first=last;
    }
    for(int j=0;j<5;j++)if(files[j] && fclose(files[j]))die("output close");
    fprintf(stderr,"{\"reads\":%llu,\"bases\":%llu,\"valid_windows\":%llu,\"sampled_occurrences\":%llu,\"raw_keys\":%zu,\"repeated_keys\":%zu,\"emitted_keys\":%zu,\"eligible_contexts\":%zu,\"record_bytes\":%zu,\"stats_per_key\":11,\"feature_bytes_per_context\":64}\n",
        (unsigned long long)reads,(unsigned long long)bases,(unsigned long long)windows,(unsigned long long)sampled,
        used,repeated,emitted,contexts,sizeof(record));
    if(output_fold==0)call_close(argv[2],contexts);
    global_close();
#ifndef SNP_CACHE_COUNTS
    fl_finish(argv[2],(unsigned)fold);
#endif
    for(size_t i=0;i<page_count;i++){if(output_fold)free(compact_pages[i]);else free(pages[i]);}free(compact_pages);
    free(pages);free(rec);quality_destroy(&qualities);kh_destroy(interior_ties,interior_ties);

#if !defined(SNP_DEFER_PHASE) && !defined(SNP_CACHE_COUNTS)
    ph_finish(argv[2],(unsigned)fold);
#endif
#ifdef SNP_CACHE_COUNTS
    collected_cache_route(argv[2],(unsigned)fold);
#else
    collected_route(argv[2],(unsigned)fold);
#endif
    return 0;
}
