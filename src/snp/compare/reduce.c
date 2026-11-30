#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include "anchor.c"

typedef struct { void *p; size_t bytes, n; } nr_map;
typedef struct { uint32_t a,b; } nr_pair;
typedef struct { uint32_t a,b; uint8_t m,kind; uint16_t reserved; } nr_event;
_Static_assert(sizeof(nr_event)==12,"event ABI");
typedef struct {
    nr_map maps[5];
    size_t n,nq;
    const uint64_t *keys;
    const uint32_t *totals,*support;
    const uint8_t *endpoint,*quality;
    uint8_t *needed,*length,*state;
    uint32_t *query_ids;
    uint64_t *query_keys,*paths;
} nr_sample;
typedef struct { uint64_t m,r,extra; } nr_counts;

static void nr_fail(const char *s) { fprintf(stderr,"native_anchor_reduce: %s\n",s);exit(2); }
static void *nr_alloc(size_t n,size_t unit) {
    if(unit && n>SIZE_MAX/unit)nr_fail("allocation overflow");
    void *p=calloc(n?n:1,unit?unit:1);if(!p)nr_fail("allocation failed");return p;
}
static char *nr_path(const char *prefix,const char *suffix) {
    size_t a=strlen(prefix),b=strlen(suffix);
    if(a>SIZE_MAX-b-1)nr_fail("path overflow");
    char *p=nr_alloc(a+b+1,1);memcpy(p,prefix,a);memcpy(p+a,suffix,b+1);return p;
}
static nr_map nr_open(const char *prefix,const char *suffix,size_t unit) {
    char *p=nr_path(prefix,suffix);int fd=open(p,O_RDONLY);free(p);
    if(fd<0)nr_fail("input open");
    struct stat s;
    if(fstat(fd,&s)||!S_ISREG(s.st_mode)||s.st_size<0||(uintmax_t)s.st_size>SIZE_MAX||
       (size_t)s.st_size%unit)nr_fail("array shape");
    nr_map m={0};m.bytes=(size_t)s.st_size;m.n=m.bytes/unit;
    m.p=m.bytes?mmap(NULL,m.bytes,PROT_READ,MAP_PRIVATE,fd,0):nr_alloc(1,8);
    if(m.p==MAP_FAILED||close(fd))nr_fail("input mapping");
    return m;
}
static void nr_close(nr_map *m) {
    if(m->bytes){if(munmap(m->p,m->bytes))nr_fail("unmap");}else free(m->p);
}
static uint64_t nr_number(const char *s) {
    if(!s||!*s||*s<'0'||*s>'9')nr_fail("invalid unsigned field");
    errno=0;char *end=NULL;unsigned long long v=strtoull(s,&end,10);
    if(errno||!end||*end)nr_fail("invalid unsigned field");
    return (uint64_t)v;
}
static void nr_tsv(const char *dir,const char *suffix,const char *header,
                   const nr_pair *pairs,size_t np,nr_counts *counts,int additions) {
    char *name=nr_path(dir,suffix);FILE *f=fopen(name,"r");free(name);
    if(!f)nr_fail("counts open");
    char *line=NULL;size_t cap=0;
    if(getline(&line,&cap,f)<0)nr_fail("missing counts header");
    line[strcspn(line,"\r\n")]=0;if(strcmp(line,header))nr_fail("counts schema");
    size_t row=0;
    while(getline(&line,&cap,f)>=0) {
        if(row>=np)nr_fail("extra counts row");
        line[strcspn(line,"\r\n")]=0;
        char *v[10]={0},*save=NULL;unsigned n=0;
        for(char *t=strtok_r(line,"\t",&save);t;t=strtok_r(NULL,"\t",&save)) {
            if(n==10)nr_fail("extra counts field");
            v[n++]=t;
        }
        if(n!=(additions?5u:9u)||nr_number(v[0])!=pairs[row].a||nr_number(v[1])!=pairs[row].b)
            nr_fail("counts pair order");
        if(additions) {
            if(nr_number(v[2])!=counts[row].m)nr_fail("old position parity");
            counts[row].extra=nr_number(v[4]);
            if(counts[row].extra>nr_number(v[3]))nr_fail("extra count bounds");
        } else {counts[row].m=nr_number(v[3]);counts[row].r=nr_number(v[6]);}
        row++;
    }
    if(ferror(f)||row!=np||fclose(f))nr_fail("counts length");
    free(line);
}
static nr_sample nr_load(const char *prefix,const char *dir,unsigned index) {
    nr_sample s={0};const char *suffix[]={".keys",".totals",".support"};
    const size_t unit[]={8,4,40};
    for(unsigned j=0;j<3;j++)s.maps[j]=nr_open(prefix,suffix[j],unit[j]);
    s.n=s.maps[0].n;
    if(!s.n||s.n>UINT32_MAX||s.maps[1].n!=s.n||s.maps[2].n!=s.n)nr_fail("sample dimensions");
    s.keys=s.maps[0].p;s.totals=s.maps[1].p;s.support=s.maps[2].p;
    for(size_t k=1;k<s.n;k++)if(s.keys[k]<=s.keys[k-1])nr_fail("keys not strictly sorted");
    char name[128];snprintf(name,sizeof name,"/sample_%u_rescue.endpoint",index);
    s.maps[3]=nr_open(dir,name,1);snprintf(name,sizeof name,"/sample_%u_rescue.quality",index);
    s.maps[4]=nr_open(dir,name,1);
    if(s.maps[3].n!=s.n||s.maps[4].n!=s.n)nr_fail("decision dimensions");
    s.endpoint=s.maps[3].p;s.quality=s.maps[4].p;
    for(size_t k=0;k<s.n;k++) {
        if(s.endpoint[k]>2||s.quality[k]>2)nr_fail("unknown decision state");
        for(unsigned j=0;j<10;j++)if(s.support[k*10+j]>s.totals[k])nr_fail("support exceeds total");
    }
    s.needed=nr_alloc(s.n,1);return s;
}
static int nr_keep(const nr_sample *a,const nr_sample *b,const nr_event *e) {
    if(e->reserved||e->kind>1||e->m>10||e->a>=a->n||e->b>=b->n)nr_fail("invalid event");
    return e->kind==1&&a->endpoint[e->a]==1&&b->endpoint[e->b]==1&&
           a->quality[e->a]!=0&&b->quality[e->b]!=0;
}
static void nr_walk(nr_sample *s) {
    for(size_t k=0;k<s->n;k++)s->nq+=s->needed[k]!=0;
    if(s->nq>=(512u<<20)/(2*STRIDE*sizeof(uint64_t)))nr_fail("path budget");
    s->query_ids=nr_alloc(s->nq,sizeof(uint32_t));s->query_keys=nr_alloc(s->nq,sizeof(uint64_t));
    s->paths=nr_alloc(s->nq,2*STRIDE*sizeof(uint64_t));s->length=nr_alloc(s->nq,2);s->state=nr_alloc(s->nq,2);
    size_t q=0;for(size_t k=0;k<s->n;k++)if(s->needed[k]){
        s->query_ids[q]=(uint32_t)k;s->query_keys[q]=s->keys[k];q++;
    }
    free(s->needed);s->needed=NULL;
    if(s->nq)unitigs(s->keys,s->totals,s->support,s->n,s->query_keys,s->nq,s->paths,s->length,s->state);
}
static size_t nr_query(const nr_sample *s,uint32_t id) {
    size_t lo=0,hi=s->nq;
    while(lo<hi){size_t mid=lo+(hi-lo)/2;if(s->query_ids[mid]<id)lo=mid+1;else hi=mid;}
    if(lo==s->nq||s->query_ids[lo]!=id)nr_fail("missing cached path");
    return lo;
}
static unsigned nr_hamming(uint64_t a,uint64_t b) {
    uint64_t x=a^b;return (unsigned)__builtin_popcountll((x|(x>>1))&UINT64_C(0x5555555555555555));
}
static unsigned nr_orientation(uint64_t ka,uint64_t kb) {
    uint64_t a=key_word(ka),b=key_word(kb),r=reverse_word(b);
    unsigned f=nr_hamming(a,b),v=nr_hamming(a,r);
    if((f!=2&&v!=2)||(f==2&&v==2)||(f<2||v<2))nr_fail("ambiguous event orientation");
    unsigned reverse=v==2;uint64_t x=a^(reverse?r:b);unsigned obj=0;
    for(unsigned j=2;j<32;j+=3)obj+=((x>>(2*(31-j)))&3)!=0;
    if(obj!=1)nr_fail("object-position contract");
    return reverse;
}
static void nr_free(nr_sample *s) {
    free(s->needed);free(s->query_ids);free(s->query_keys);free(s->paths);free(s->length);free(s->state);
    for(unsigned k=0;k<5;k++)nr_close(s->maps+k);
}

int main(int argc,char **argv) {
    if(argc<7){fputs("usage: reduce native_dir pairs.u32x2 counts.tsv events.tsv prefixA prefixB [prefix...]\n",stderr);return 64;}
    uint16_t endian=1;if(*(uint8_t*)&endian!=1)nr_fail("little endian required");
    size_t ns=(size_t)argc-5;
    nr_map pm=nr_open(argv[2],"",sizeof(nr_pair));nr_pair *pairs=pm.p;size_t np=pm.n;
    if(!np)nr_fail("empty pair list");
    for(size_t i=0;i<np;i++)if(pairs[i].a>=ns||pairs[i].b>=ns||pairs[i].a==pairs[i].b)nr_fail("pair index");
    nr_counts *counts=nr_alloc(np,sizeof(*counts));
    nr_tsv(argv[1],"/predictions.tsv","a\tb\tM\tM_new\tR\tR_guarded\tR_new\tprediction\tseed_hits",pairs,np,counts,0);
    nr_tsv(argv[1],"/additions.tsv","a\tb\told_positions\tcandidate_extras\tconfirmed_extras",pairs,np,counts,1);
    nr_sample *samples=nr_alloc(ns,sizeof(*samples));
    for(size_t i=0;i<ns;i++)samples[i]=nr_load(argv[i+5],argv[1],(unsigned)i);
    nr_map *events=nr_alloc(np,sizeof(*events));
    for(size_t p=0;p<np;p++) {
        char suffix[80];snprintf(suffix,sizeof suffix,"/pair_%zu.events",p);events[p]=nr_open(argv[1],suffix,sizeof(nr_event));
        nr_event *ev=events[p].p;nr_sample *a=samples+pairs[p].a,*b=samples+pairs[p].b;uint64_t exact=0,kept=0;
        for(size_t i=0;i<events[p].n;i++) {
            int keep=nr_keep(a,b,ev+i);
            if(!ev[i].kind&&a->quality[ev[i].a]&&b->quality[ev[i].b])exact+=ev[i].m;
            if(keep){a->needed[ev[i].a]=b->needed[ev[i].b]=1;kept++;}
        }
        if(exact!=counts[p].m||kept!=counts[p].r)nr_fail("event count parity");
    }
    for(size_t i=0;i<ns;i++)nr_walk(samples+i);
    FILE *out=fopen(argv[3],"wx"),*audit=fopen(argv[4],"wx");if(!out||!audit)nr_fail("exclusive output open");
    fputs("a\tb\tM_new\tconfirmed_extras\tR_anchored\testimated_snps\n",out);
    fputs("pair\ta\tb\tkey_a\tkey_b\treverse\tanchor_sides\n",audit);
    for(size_t p=0;p<np;p++) {
        nr_sample *a=samples+pairs[p].a,*b=samples+pairs[p].b;nr_event *ev=events[p].p;uint64_t accepted=0;
        for(size_t i=0;i<events[p].n;i++)if(nr_keep(a,b,ev+i)) {
            size_t ia=nr_query(a,ev[i].a),ib=nr_query(b,ev[i].b);
            uint64_t ka=a->keys[ev[i].a],kb=b->keys[ev[i].b];unsigned reverse=nr_orientation(ka,kb);
            int mask=anchor_match(a->paths+ia*2*STRIDE,a->length+ia*2,b->paths+ib*2*STRIDE,b->length+ib*2,reverse);
            if(mask<0)nr_fail("anchor API contract");
            accepted+=mask!=0;
            fprintf(audit,"%zu\t%u\t%u\t%" PRIu64 "\t%" PRIu64 "\t%u\t%d\n",p,pairs[p].a,pairs[p].b,ka,kb,reverse,mask);
        }
        if(counts[p].extra>UINT64_MAX-counts[p].m||accepted>UINT64_MAX-counts[p].m-counts[p].extra)nr_fail("count overflow");
        double estimate=(double)(counts[p].m+counts[p].extra+accepted)/10;
        fprintf(out,"%u\t%u\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t%.17g\n",pairs[p].a,pairs[p].b,counts[p].m,counts[p].extra,accepted,estimate);
    }
    if(fclose(out)||fclose(audit))nr_fail("output close");
    for(size_t i=0;i<np;i++)nr_close(events+i);
    for(size_t i=0;i<ns;i++)nr_free(samples+i);
    free(events);free(samples);free(counts);nr_close(&pm);return 0;
}
