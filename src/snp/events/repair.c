/* Reuse the frozen flank ABI and I/O checks; no change to the SNP comparator. */
#define main frozen_comparator_unused
#include "anchor_compare.c"
#undef main

#ifndef GRAPH_BITS
#define GRAPH_BITS 22
#endif
#define MASK31 UINT64_C(0x3fffffffffffffff)
typedef struct { uint64_t key; unsigned char in, out, used, pad[5]; } node;
_Static_assert(sizeof(node)==16,"bounded graph slot");
typedef struct { node *slots; size_t size, used; } graph;
enum { STOP_LIMIT, STOP_ABSENT, STOP_BRANCH, STOP_RECIPROCAL, STOP_CYCLE, STOP_CONFLICT };

static uint64_t mix64(uint64_t x) {
    x+=UINT64_C(0x9e3779b97f4a7c15);
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
static node *lookup(graph *g,uint64_t key) {
    if(!g->size)return NULL;
    size_t i=mix64(key)&(g->size-1);
    while(g->slots[i].used) {
        if(g->slots[i].key==key)return g->slots+i;
        i=(i+1)&(g->size-1);
    }
    return NULL;
}
static void grow(graph *g) {
    size_t n=g->size?g->size*2:1024;
    if(n>((size_t)1<<GRAPH_BITS))fail("graph cap reached; no partial repair output");
    node *slots=calloc(n,sizeof(*slots));
    if(!slots)fail("graph allocation");
    for(size_t j=0;j<g->size;j++)if(g->slots[j].used) {
        size_t i=mix64(g->slots[j].key)&(n-1);
        while(slots[i].used)i=(i+1)&(n-1);
        slots[i]=g->slots[j];
    }
    free(g->slots);g->slots=slots;g->size=n;
}
static node *insert(graph *g,uint64_t key) {
    node *old=lookup(g,key);
    if(old)return old;
    if(!g->size || 10*(g->used+1)>7*g->size)grow(g);
    size_t i=mix64(key)&(g->size-1);
    while(g->slots[i].used)i=(i+1)&(g->size-1);
    g->slots[i].key=key;g->slots[i].used=1;++g->used;
    return g->slots+i;
}
static void edge(graph *g,uint64_t word) {
    insert(g,word>>2)->out|=1u<<(word&3);
    insert(g,word&MASK31)->in|=1u<<(word>>62);
}
static graph build_graph(sample *s,uint64_t *segments) {
    graph g={0};size_t k=0;
    for(size_t j=0;j<s->nf;j++) {
        flank *f=s->flanks+j;
        while(k<s->n && (s->keys[k]>>20)<f->ctx)++k;
        if(k==s->n || (s->keys[k]>>20)!=f->ctx)fail("missing central consensus");
        if(!supported(s,k))continue;
        unsigned char seq[160],strong[160],identity[160];
        decode(s->keys[k],f,seq,strong,identity);
        uint64_t fw=0,rv=0;uint32_t valid=0;
        for(int p=0;p<160;p++) {
            fw=(fw<<2)|seq[p];rv=(rv>>2)|((uint64_t)(seq[p]^3)<<62);
            valid=(valid<<1)|identity[p];
            if(p>=31 && valid==UINT32_MAX) {
                edge(&g,fw);edge(&g,rv);++*segments;
            }
        }
    }
    return g;
}
static int single(unsigned char mask) { return mask && !(mask&(mask-1)); }
static unsigned base_of(unsigned char mask) {
    for(unsigned b=0;b<4;b++)if(mask==(1u<<b))return b;
    fail("non-singleton transition");return 0;
}
static unsigned extend(graph *g,uint64_t anchor,int side,unsigned char seq[160],
                       unsigned char identity[160],int *reason) {
    uint64_t current=side?(anchor&MASK31):(anchor>>2),visited[65];
    unsigned char proposal[64];unsigned walked=0,nv=1;
    visited[0]=current;*reason=STOP_LIMIT;
    for(unsigned j=0;j<64;j++) {
        node *n=lookup(g,current);
        if(!n){*reason=STOP_ABSENT;break;}
        unsigned char mask=side?n->out:n->in;
        if(!mask){*reason=STOP_ABSENT;break;}
        if(!single(mask)){*reason=STOP_BRANCH;break;}
        unsigned base=base_of(mask);
        uint64_t next=side?((current<<2)&MASK31)|base:((uint64_t)base<<60)|(current>>2);
        node *back=lookup(g,next);
        unsigned char reverse=back?(side?back->in:back->out):0;
        unsigned old=side?(unsigned)(current>>60):(unsigned)(current&3);
        if(reverse!=(1u<<old)){*reason=STOP_RECIPROCAL;break;}
        int cycle=0;
        for(unsigned i=0;i<nv;i++)if(visited[i]==next)cycle=1;
        if(cycle){*reason=STOP_CYCLE;break;}
        unsigned p=side?96+j:63-j;
        if(identity[p] && seq[p]!=base){*reason=STOP_CONFLICT;return 0;}
        proposal[j]=base;++walked;visited[nv++]=next;current=next;
    }
    unsigned filled=0;
    for(unsigned j=0;j<walked;j++) {
        unsigned p=side?96+j:63-j;
        if(!identity[p]) {seq[p]=proposal[j];identity[p]=1;++filled;}
    }
    return filled;
}
static void write_bytes(const char *prefix,const char *ext,const void *data,size_t n) {
    FILE *f=create(prefix,ext);
    if(fwrite(data,1,n,f)!=n || fclose(f))fail("output write");
}
#ifndef REPAIR_NO_MAIN
int main(int argc,char **argv) {
    if(argc!=3){fprintf(stderr,"usage: repair input_prefix output_prefix\n");return 64;}
    uint32_t endian=1;
    if(*(unsigned char*)&endian!=1 || NUM_CODENS!=11)fail("requires frozen little-endian32base ABI");
    const char *exts[]={".keys",".totals",".support",".selector",".coverage",".flanks",".repair.tsv",".repair.json"};
    for(unsigned j=0;j<8;j++) {
        char *p=path(argv[2],exts[j]);FILE *f=fopen(p,"rb");free(p);
        if(f){fclose(f);fail("output already exists; refusing overwrite");}
    }
    sample s=load(argv[1]);uint64_t segments=0,fills=0,repaired=0,eligible=0;
    graph g=build_graph(&s,&segments);size_t k=0;
    FILE *details=create(argv[2],".repair.tsv");
    if(fprintf(details,"context\teligible\tfilled_left\tfilled_right\tleft_stop\tright_stop\n")<0)fail("header write");
    for(size_t j=0;j<s.nf;j++) {
        flank *f=s.flanks+j;
        while(k<s.n && (s.keys[k]>>20)<f->ctx)++k;
        if(k==s.n || (s.keys[k]>>20)!=f->ctx)fail("missing anchor");
        unsigned added[2]={0,0};int reason[2]={-1,-1},ok=supported(&s,k);
        if(ok) {
            unsigned char seq[160],strong[160],identity[160];
            decode(s.keys[k],f,seq,strong,identity);++eligible;
            uint64_t anchor=reverse_reorder_unituple_by_coden_pattern64(s.keys[k]);
            for(int side=0;side<2;side++) {
                added[side]=extend(&g,anchor,side,seq,identity,&reason[side]);
                for(int i=0;i<64;i++) {
                    int p=(side?96:0)+i;
                    if(identity[p] && !(f->depth[side]&(UINT64_C(1)<<i))) {
                        uint64_t shift=2*(i%32),mask=UINT64_C(3)<<shift;
                        f->bases[side][i/32]=(f->bases[side][i/32]&~mask)|((uint64_t)seq[p]<<shift);
                        f->depth[side]|=UINT64_C(1)<<i;
                    }
                }
            }
            fills+=added[0]+added[1];repaired+=!!(added[0]+added[1]);
        }
        if(fprintf(details,"%"PRIu64"\t%d\t%u\t%u\t%d\t%d\n",f->ctx,ok,added[0],added[1],reason[0],reason[1])<0)
            fail("detail write");
    }
    if(fclose(details))fail("detail close");
    write_bytes(argv[2],".keys",s.keys,s.n*8);
    write_bytes(argv[2],".totals",s.totals,s.n*4);
    write_bytes(argv[2],".support",s.support,s.n*40);
    write_bytes(argv[2],".flanks",s.flank_file,64+s.nf*80);
    for(unsigned i=3;i<=4;i++) {
        size_t n;void *v=read_file(argv[1],exts[i],&n);
        write_bytes(argv[2],exts[i],v,n);free(v);
    }
    FILE *f=create(argv[2],".repair.json");
    if(fprintf(f,"{\"eligible_anchors\":%"PRIu64",\"known32_segments\":%"PRIu64
        ",\"graph_nodes\":%zu,\"graph_slots\":%zu,\"graph_bytes\":%zu,\"repaired_anchors\":%"PRIu64
        ",\"filled_identity_bases\":%"PRIu64",\"strong_masks_changed\":false}\n",
        eligible,segments,g.used,g.size,g.size*sizeof(node),repaired,fills)<0 || fclose(f))fail("stats write");
    free(g.slots);release(&s);return 0;
}
#endif
