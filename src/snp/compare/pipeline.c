#define main legacy_exact_pipeline_main
#include "../events/base_pipeline.c"
#undef main

typedef struct {
    size_t n;
    const uint64_t *keys;
    const uint32_t *total, *support;
    const uint8_t *base, *endpoint, *quality;
} amp_sample;
typedef struct { uint32_t a,b; uint8_t multiplicity,kind; uint16_t reserved; } amp_event;
typedef struct { amp_event *data; size_t n,capacity; } amp_events;
typedef struct { double expected, weight; uint32_t informative, state; } interior;
_Static_assert(sizeof(interior)==24,"interior layout");
_Static_assert(sizeof(amp_event)==12,"event layout");
int amp_exact_queries(const amp_sample *,const amp_sample *,amp_events *);
int amp_propose(const amp_sample *,const amp_sample *,amp_events *,uint64_t *);
int amp_reduce(const amp_sample *,const amp_sample *,const amp_events *,uint64_t *,double *);
void amp_free(amp_events *);

static void discard_search(const char *prefix) {
    const char *suffixes[]={".queries",".neighbors"};
    for(unsigned i=0;i<2;i++) {
        char *name=path(prefix,suffixes[i]);struct stat st;
        if(stat(name,&st)||unlink(name))die("owned intermediate cleanup");
        fprintf(stderr,"{\"retired_search_bytes\":%llu,\"path\":\"%s\"}\n",
                (unsigned long long)st.st_size,name);
        free(name);
    }
}

static void endpoint_cache(sample *s,uint8_t *state,const char *out) {
    size_t nq=0;
    for(size_t i=0;i<s->n;i++)nq+=s->needed[i]&&state[i]==2;
    uint32_t *ids=alloc(nq,4);size_t k=0;
    for(size_t i=0;i<s->n;i++)if(s->needed[i]&&state[i]==2)ids[k++]=(uint32_t)i;
    write_array(out,".queries",ids,nq,4);
    if(nq) {
        char *kf=path(s->prefix,".keys"),*tf=path(s->prefix,".totals");
        char *qf=path(out,".queries"),*ef=path(out,".eligible"),*of=path(out,".neighbors");
        write_array(out,".eligible",s->eligible,s->n,1);
        char *argv[]={"endpoint_search",kf,tf,qf,ef,of,NULL};
        if(endpoint_search_main(6,argv))die("endpoint search");
        size_t n;endpoint *nb=read_array(out,".neighbors",sizeof(*nb),&n);
        if(n!=nq)die("endpoint output size");
        for(size_t i=0;i<nq;i++) {
            uint32_t child=ids[i],parent=nb[i].parent;state[child]=1;
            if(parent==UINT32_MAX)continue;
            if(parent>=s->n||!s->eligible[parent]||s->totals[parent]<=s->totals[child])die("endpoint parent");
            double q=s->selector[3*(size_t)parent+2],tail;
            uint8_t eligible=1,keep,fallback;size_t bad;
            if(qc_nb_score(1,s->totals+child,s->totals+parent,&q,&nb[i].distance,&eligible,
                coeff,.001,&tail,&keep,&fallback,&bad))die("endpoint score");
            state[child]=keep;
        }
        free(nb);
        if(unlink(ef))die("owned eligibility cleanup");
        free(kf);free(tf);free(qf);free(ef);free(of);
    } else write_array(out,".neighbors",ids,0,1);
    fprintf(stderr,"{\"endpoint_queries\":%zu,\"prefix\":\"%s\"}\n",nq,s->prefix);
    free(ids);discard_search(out);
}

#include "../events/additions.h"

int nr_pipeline_main(int argc,char **argv) {
    if(argc<5) {fputs("usage: amp_pipeline new_output_dir pairs.u32x2 prefixA prefixB [prefix...]\n",stderr);return 64;}
    uint16_t endian=1;if(*(uint8_t*)&endian!=1)die("little endian required");
    unsigned ns=(unsigned)argc-3;size_t np;pair *pairs=read_array(argv[2],"",sizeof(pair),&np);
    for(size_t i=0;i<np;i++)if(pairs[i].a>=ns||pairs[i].b>=ns||pairs[i].a==pairs[i].b)die("pair index");
    if(mkdir(argv[1],0700))die("output directory must be new");
    sample *s=alloc(ns,sizeof(*s));amp_sample *views=alloc(ns,sizeof(*views));
    uint8_t **ep=alloc(ns,sizeof(*ep)),**quality=alloc(ns,sizeof(*quality));
    mask_samples=s;position_masks=alloc(ns,sizeof(*position_masks));
    for(unsigned i=0;i<ns;i++) {
        s[i]=load(argv[i+3]);size_t n;
        position_masks[i]=mask_load(s+i,0,1);
        interior *v=read_array(s[i].prefix,".interior",sizeof(*v),&n);
        if(n!=s[i].n)die("interior size");
        ep[i]=alloc(n,1);quality[i]=alloc(n,1);memset(ep[i],2,n);
        for(size_t k=0;k<n;k++) {
            if(!isfinite(v[k].expected)||!isfinite(v[k].weight)||v[k].expected<0||v[k].expected>4||
               v[k].weight<0||v[k].weight>4||v[k].informative>4||v[k].state>2)die("interior values");
            unsigned state=(v[k].expected<4||v[k].informative<4)?2:(v[k].weight>=4?1:0);
            if(v[k].state!=state)die("interior decision mismatch");
            quality[i][k]=(uint8_t)state;
        }
        free(v);
        memset(s[i].needed,1,n);
        char suffix[64];snprintf(suffix,sizeof suffix,"/sample_%u_local",i);
        char *out=path(argv[1],suffix);screen(s+i,out,0);discard_search(out);free(out);
        memset(s[i].needed,0,n);
        views[i]=(amp_sample){n,s[i].keys,s[i].totals,s[i].support,s[i].keep,ep[i],quality[i]};
    }
    for(size_t p=0;p<np;p++)extra_queries(s+pairs[p].a,s+pairs[p].b);
    for(size_t p=0;p<np;p++) {
        unsigned a=pairs[p].a,b=pairs[p].b;amp_events ev={0};
        if(amp_exact_queries(views+a,views+b,&ev))die("exact query construction");
        for(size_t j=0;j<ev.n;j++)s[a].needed[ev.data[j].a]=s[b].needed[ev.data[j].b]=1;
        amp_free(&ev);
    }
    for(unsigned i=0;i<ns;i++) {
        char suffix[64];snprintf(suffix,sizeof suffix,"/sample_%u_exact",i);
        char *out=path(argv[1],suffix);endpoint_cache(s+i,ep[i],out);free(out);
        memset(s[i].needed,0,s[i].n);
    }
    amp_events *events=alloc(np,sizeof(*events));uint64_t *hits=alloc(np,sizeof(*hits));
    for(size_t p=0;p<np;p++) {
        unsigned a=pairs[p].a,b=pairs[p].b;
        if(amp_propose(views+a,views+b,events+p,hits+p))die("event construction");
        for(size_t j=0;j<events[p].n;j++)if(events[p].data[j].kind) {
            s[a].needed[events[p].data[j].a]=s[b].needed[events[p].data[j].b]=1;
        }
        char suffix[64];snprintf(suffix,sizeof suffix,"/pair_%zu.events",p);
        write_array(argv[1],suffix,events[p].data,events[p].n,sizeof(amp_event));
    }
    for(unsigned i=0;i<ns;i++) {
        char suffix[64];snprintf(suffix,sizeof suffix,"/sample_%u_rescue",i);
        char *out=path(argv[1],suffix);endpoint_cache(s+i,ep[i],out);
        write_array(out,".endpoint",ep[i],s[i].n,1);
        write_array(out,".quality",quality[i],s[i].n,1);free(out);
    }
    char *extra_name=path(argv[1],"/additions.tsv");FILE *extra=fopen(extra_name,"wx");
    if(!extra)die("addition output open");free(extra_name);
    fputs("a\tb\told_positions\tcandidate_extras\tconfirmed_extras\n",extra);
    char *name=path(argv[1],"/predictions.tsv");FILE *out=fopen(name,"wx");if(!out)die("output open");
    fputs("a\tb\tM\tM_new\tR\tR_guarded\tR_new\tprediction\tseed_hits\n",out);
    for(size_t p=0;p<np;p++) {
        uint64_t c[5];double pred;unsigned a=pairs[p].a,b=pairs[p].b;
        if(amp_reduce(views+a,views+b,events+p,c,&pred))die("event reduction");
        uint64_t added[3];added_counts(s+a,s+b,ep[a],ep[b],quality[a],quality[b],added);
        if(added[0]!=c[1])die("old exact position parity");
        fprintf(extra,"%u\t%u\t%llu\t%llu\t%llu\n",a,b,
            (unsigned long long)added[0],(unsigned long long)added[1],(unsigned long long)added[2]);
        fprintf(out,"%u\t%u\t%llu\t%llu\t%llu\t%llu\t%llu\t%.17g\t%llu\n",a,b,
                (unsigned long long)c[0],(unsigned long long)c[1],(unsigned long long)c[2],
                (unsigned long long)c[3],(unsigned long long)c[4],pred,(unsigned long long)hits[p]);
        amp_free(events+p);
    }
    if(fclose(extra))die("addition close");
    if(fclose(out))die("output close");
    free(name);
    for(unsigned i=0;i<ns;i++) {
        free(position_masks[i]);
        free(s[i].keys);free(s[i].totals);free(s[i].support);free(s[i].selector);
        free(s[i].coverage);free(s[i].keep);free(s[i].needed);free(s[i].eligible);
        free(ep[i]);free(quality[i]);
    }
    free(position_masks);free(events);free(hits);free(ep);free(quality);free(views);free(s);free(pairs);return 0;
}
