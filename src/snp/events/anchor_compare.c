#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../../sketch_rearrange.h"

#ifndef EVENT_CAP
#define EVENT_CAP 1000000u
#endif
typedef struct {
    uint64_t ctx;
    uint32_t n, repeats;
    uint64_t bases[2][2], call[2], depth[2];
} flank;
_Static_assert(sizeof(flank) == 80, "frozen flank ABI");
typedef struct {
    uint64_t *keys;
    uint32_t *totals, (*support)[10];
    void *flank_file;
    flank *flanks;
    size_t n, nf;
} sample;
typedef struct { uint64_t key[4], ctx; int position; } event;
static event *events;
static size_t ne, cap;

static void fail(const char *s) { fprintf(stderr, "%s\n", s); exit(2); }
static char *path(const char *prefix, const char *ext) {
    size_t n = strlen(prefix)+strlen(ext)+1;
    char *p = malloc(n);
    if (!p) fail("path allocation");
    snprintf(p,n,"%s%s",prefix,ext);
    return p;
}
static void *read_file(const char *prefix, const char *ext, size_t *bytes) {
    char *p = path(prefix,ext);
    FILE *f = fopen(p,"rb");
    free(p);
    if (!f || fseek(f,0,SEEK_END)) fail("input open/seek");
    long n = ftell(f);
    if (n < 0 || n > (1L<<30) || fseek(f,0,SEEK_SET)) fail("input size/seek");
    void *v = malloc(n ? (size_t)n : 1);
    if (!v || fread(v,1,(size_t)n,f) != (size_t)n || fclose(f)) fail("input read");
    *bytes = (size_t)n;
    return v;
}
static sample load(const char *prefix) {
    sample s = {0}; size_t n;
    s.keys = read_file(prefix,".keys",&n);
    if (n%8) fail("key shape");
    s.n=n/8;
    s.totals=read_file(prefix,".totals",&n);
    if (n != s.n*4) fail("total shape");
    s.support=read_file(prefix,".support",&n);
    if (n != s.n*40) fail("support shape");
    for (size_t i=0;i<s.n;i++) {
        if (i && (s.keys[i]>>20) <= (s.keys[i-1]>>20)) fail("keys not unique sorted contexts");
        for (int j=0;j<10;j++) if(s.support[i][j]>s.totals[i]) fail("support exceeds total");
    }
    s.flank_file=read_file(prefix,".flanks",&n);
    if(n<64 || (n-64)%80) fail("flank shape");
    uint64_t *h=s.flank_file;
    if(h[0]!=UINT64_C(0x314b4c464453534b) || h[1]!=2 || (h[2]!=0 && h[2]!=4) || h[3]!=64 ||
       h[4]!=(n-64)/80 || h[5]!=80 || h[6]!=4 || h[7]!=90) fail("unsupported flank header");
    s.nf=(n-64)/80; s.flanks=(flank*)(h+8);
    for(size_t i=0;i<s.nf;i++) {
        if(i && s.flanks[i].ctx<=s.flanks[i-1].ctx) fail("flanks not unique sorted");
        if(s.flanks[i].n<4) fail("invalid flank occurrence count");
        for(int j=0;j<2;j++) if(s.flanks[i].call[j]&~s.flanks[i].depth[j]) fail("call without depth");
    }
    return s;
}
static int supported(sample *s,size_t i) {
    uint64_t t=s->totals[i];
    if(t<4) return 0;
    for(int j=0;j<10;j++) if(10*(uint64_t)s->support[i][j]<9*t) return 0;
    return 1;
}
static void decode(uint64_t key,const flank *f,unsigned char seq[160],unsigned char ok[160],unsigned char key_ok[160]) {
    uint64_t w=reverse_reorder_unituple_by_coden_pattern64(key);
    for(int i=0;i<32;i++) { seq[64+i]=(w>>(2*(31-i)))&3; ok[64+i]=key_ok[64+i]=1; }
    for(int side=0;side<2;side++) for(int i=0;i<64;i++) {
        int ix=(side?96:0)+i;
        seq[ix]=(f->bases[side][i/32]>>(2*(i%32)))&3;
        ok[ix]=(f->call[side]>>i)&1;
        key_ok[ix]=(f->depth[side]>>i)&1;
    }
}
static int cmp_words(const uint64_t *a,const uint64_t *b,int n) {
    for(int j=0;j<n;j++) if(a[j]!=b[j]) return a[j]<b[j]?-1:1;
    return 0;
}
static void encode63(const unsigned char *s,int reverse,uint64_t out[2]) {
    out[0]=out[1]=0;
    for(int i=0;i<63;i++) {
        unsigned b=reverse?(s[62-i]^3):s[i];
        int j=i<32?0:1;
        out[j]=(out[j]<<2)|b;
    }
}
static void make_key(const unsigned char *a,const unsigned char *b,uint64_t key[4]) {
    uint64_t pair[2][4];
    for(int rev=0;rev<2;rev++) {
        uint64_t aa[2],bb[2];
        encode63(a,rev,aa); encode63(b,rev,bb);
        int swap=cmp_words(aa,bb,2)>0;
        memcpy(pair[rev],swap?bb:aa,16);
        memcpy(pair[rev]+2,swap?aa:bb,16);
    }
    memcpy(key,pair[cmp_words(pair[0],pair[1],4)>0],32);
}
static void add(const unsigned char *a,const unsigned char *b,uint64_t ctx,int pos) {
    if(ne>=EVENT_CAP) fail("event cap reached; incomplete result");
    if(ne==cap) {
        size_t next=cap?cap*2:1024;
        if(next>EVENT_CAP) next=EVENT_CAP;
        void *v=realloc(events,next*sizeof(*events));
        if(!v) fail("event allocation");
        events=v;cap=next;
    }
    make_key(a,b,events[ne].key);events[ne].ctx=ctx;events[ne].position=pos;++ne;
}
static int cmp_event(const void *a,const void *b) {
    return cmp_words(((const event*)a)->key,((const event*)b)->key,4);
}
static FILE *create(const char *prefix,const char *ext) {
    char *p=path(prefix,ext);FILE *f=fopen(p,"wx");free(p);
    if(!f) fail("output open; overwrite forbidden");
    return f;
}
static void release(sample *s) {
    free(s->keys);free(s->totals);free(s->support);free(s->flank_file);
}
int main(int argc,char **argv) {
    if(argc!=4) { fprintf(stderr,"usage: anchor_compare A_prefix B_prefix output_prefix\n");return 64; }
    uint32_t endian=1;
    if(*(unsigned char*)&endian!=1 || NUM_CODENS!=11) fail("requires frozen little-endian32-base pattern");
    for(int i=0;i<2;i++) {
        char *p=path(argv[3],i?".json":".events.tsv");FILE *f=fopen(p,"rb");free(p);
        if(f) { fclose(f);fail("output already exists; refusing overwrite"); }
    }
    sample a=load(argv[1]),b=load(argv[2]);
    uint64_t fold=((uint64_t*)a.flank_file)[2];
    if(fold!=((uint64_t*)b.flank_file)[2])fail("fold mismatch");
    size_t ai=0,bi=0,ak=0,bk=0;
    uint64_t shared=0,full=0,eligible=0,called=0,candidates=0,incomplete=0;
    while(ai<a.nf && bi<b.nf) {
        flank *af=&a.flanks[ai],*bf=&b.flanks[bi];
        if(af->ctx<bf->ctx) {++ai;continue;}
        if(af->ctx>bf->ctx) {++bi;continue;}
        ++shared;
        while(ak<a.n && (a.keys[ak]>>20)<af->ctx) ++ak;
        while(bk<b.n && (b.keys[bk]>>20)<bf->ctx) ++bk;
        if(ak==a.n || bk==b.n || (a.keys[ak]>>20)!=af->ctx || (b.keys[bk]>>20)!=bf->ctx)
            fail("flank context lacks central consensus");
        if(a.keys[ak]==b.keys[bk]) {
            ++full;
            if(supported(&a,ak) && supported(&b,bk)) {
                ++eligible;unsigned char as[160],bs[160],ao[160],bo[160],am[160],bm[160];
                decode(a.keys[ak],af,as,ao,am);decode(b.keys[bk],bf,bs,bo,bm);
                for(int pos=32;pos<128;pos++) {
                    if(pos>=64 && pos<96) continue;
                    if(!ao[pos] || !bo[pos]) continue;
                    ++called;
                    if(as[pos]==bs[pos]) continue;
                    ++candidates;int all=1;
                    for(int j=pos-31;j<=pos+31;j++) if(!am[j] || !bm[j]) {all=0;break;}
                    if(all) add(as+pos-31,bs+pos-31,af->ctx,pos-64);
                    else ++incomplete;
                }
            }
        }
        ++ai;++bi;
    }
    if(ne) qsort(events,ne,sizeof(*events),cmp_event);
    FILE *f=create(argv[3],".events.tsv");
    if(fprintf(f,"A0\tA1\tB0\tB1\tobservations\texample_context\texample_offset\n")<0) fail("event header write");
    size_t unique=0;
    for(size_t i=0;i<ne;) {
        size_t j=i+1;
        while(j<ne && !cmp_event(&events[i],&events[j])) ++j;
        event *e=&events[i];
        if(fprintf(f,"%016"PRIx64"\t%016"PRIx64"\t%016"PRIx64"\t%016"PRIx64"\t%zu\t%"PRIu64"\t%d\n",
            e->key[0],e->key[1],e->key[2],e->key[3],j-i,e->ctx,e->position)<0) fail("event write");
        ++unique;i=j;
    }
    if(fclose(f)) fail("event close");
    f=create(argv[3],".json");
    if(fprintf(f,"{\"fold\":%"PRIu64",\"shared_contexts\":%"PRIu64",\"same_full_word\":%"PRIu64
       ",\"eligible_anchors\":%"PRIu64",\"called_base_observations\":%"PRIu64
       ",\"candidate_observations\":%"PRIu64",\"incomplete_neighborhood\":%"PRIu64
       ",\"accepted_observations\":%zu,\"distinct_signatures\":%zu,\"status\":\"%s\"}\n",
       fold,shared,full,eligible,called,candidates,incomplete,ne,unique,eligible?"observed_count":"insufficient_shared_anchors")<0)
       fail("stats write");
    if(fclose(f)) fail("stats close");
    release(&a);release(&b);free(events);return 0;
}
