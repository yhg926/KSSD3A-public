/* Same key, flank and window definitions as the frozen variant counter. */
#define main archived_anchor_entry
#include "phase_anchors.c"
#undef main

int center_required(const uint64_t k[4]);
size_t linked_count(const event *e, size_t n);
#include "../../../klib/khash.h"
#include <math.h>
typedef struct { uint64_t w[4]; } signature;
static khint_t sig_hash(signature s){
    uint64_t h=0;
    for(unsigned j=0;j<4;j++) {
        h^=s.w[j];h^=h>>30;h*=UINT64_C(0xbf58476d1ce4e5b9);h^=h>>27;
    }
    return (khint_t)(h^(h>>32));
}
static int sig_equal(signature a, signature b){return !memcmp(a.w,b.w,sizeof(a.w));}
KHASH_INIT(sites,signature,char,0,sig_hash,sig_equal)

static void write_site_rate(size_t agreeing, double snps) {
    if (!agreeing) return; /* No matched denominator, even when the numerator is zero. */
    const double length = agreeing + snps;
    const double distance = snps / length;
    printf(",\"effective_sites\":%.17g,\"snp_distance\":%.17g,\"snp_identity_proxy\":%.17g",
           length, distance, 1.0 - distance);
}

int main(int argc, char **argv) {
    if ((argc != 4 && argc != 5) || (strcmp(argv[3], "local") && strcmp(argv[3], "phase"))) return 64;
    double snps = 0;
    if (argc == 5) {
        char *end;
        snps = strtod(argv[4], &end);
        if (end == argv[4] || *end || !isfinite(snps) || snps < 0) return 64;
    }
    const int local = !strcmp(argv[3], "local");
    sample a = load(argv[1]), b = load(argv[2]);
    if (a.fold != b.fold || (a.fold!=0 && a.fold!=4) || NUM_CODENS != 11) fail("unsupported evidence");
    khash_t(sites) *seen=kh_init(sites);if(!seen)fail("site allocation");
    size_t ai=0, bi=0, ak=0, bk=0, observations=0;
    while (ai<a.nf && bi<b.nf) {
        flank *af=&a.flanks[ai], *bf=&b.flanks[bi];
        if (af->ctx < bf->ctx) { ++ai; continue; }
        if (af->ctx > bf->ctx) { ++bi; continue; }
        while (ak<a.n && (a.keys[ak]>>20)<af->ctx) ++ak;
        while (bk<b.n && (b.keys[bk]>>20)<bf->ctx) ++bk;
        if (ak==a.n || bk==b.n || a.keys[ak]>>20!=af->ctx || b.keys[bk]>>20!=bf->ctx)
            fail("orphan flank");
        if (a.keys[ak]==b.keys[bk] && supported(&a,ak) && supported(&b,bk)) {
            unsigned char x[160], y[160], xo[160], yo[160], xm[160], ym[160];
            unsigned unavailable[161]={0};
            decode(a.keys[ak],af,x,xo,xm); decode(b.keys[bk],bf,y,yo,ym);
            for (int i=0;i<160;i++) unavailable[i+1]=unavailable[i]+(!xm[i] || !ym[i]);
            for (int p=32;p<128;p++) {
                if ((p>=64 && p<96) || !xo[p] || !yo[p] || x[p]!=y[p]) continue;
                if (unavailable[p+32]!=unavailable[p-31]) continue;
                signature sig;int inserted;make_key(x+p-31,y+p-31,sig.w);
                kh_put(sites,seen,sig,&inserted);
                if(inserted<0 || kh_size(seen)>EVENT_CAP)fail("distinct site capacity");
                ++observations;
            }
        }
        ++ai; ++bi;
    }
    release(&a); release(&b);
    size_t k=0, signatures=kh_size(seen);
    if(local){
        events=calloc(signatures?signatures:1,sizeof(*events));if(!events)fail("site allocation");
        for(khint_t i=kh_begin(seen);i!=kh_end(seen);i++)if(kh_exist(seen,i)){
            const uint64_t *w=kh_key(seen,i).w;
            if(center_required(w))memcpy(events[k++].key,w,32);
        }
    }
    kh_destroy(sites,seen);
    size_t invariant=local ? linked_count(events,k) : signatures;
    printf("{\"observations\":%zu,\"signatures\":%zu,\"comparable_invariant\":%zu",
            observations,signatures,invariant);
    if(argc==5) write_site_rate(invariant,snps);
    puts("}");
    free(events);
    return 0;
}

/* Use the archived linkage implementation's public-in-this-translation-unit
   primitives. Equal centers and different centers cannot link to each other. */
#define main archived_link_entry
#define fail link_fail
#include "link_windows.c"
#undef fail
#undef main
size_t linked_count(const event *e, size_t n) {
    if (!n) return 0;
    unsigned *parent=malloc(n*sizeof(*parent));
    key *keys=malloc(10*n*sizeof(*keys));
    if (!keys || !parent) fail("link allocation");
    for (unsigned i=0;i<n;i++) {
        unsigned char a[63],b[63];
        unpack63(e[i].key[0],e[i].key[1],a); unpack63(e[i].key[2],e[i].key[3],b);
        parent[i]=i;
        for (unsigned j=0;j<10;j++) {
            unsigned p=2+3*j;
            keys[10*i+j]=window_key(a+31-p,b+31-p,p,i);
        }
    }
    qsort(keys,10*n,sizeof(*keys),cmp);
    size_t count=n;
    for (size_t i=1;i<10*n;i++) if (same(keys[i-1],keys[i])) {
        unsigned x=root(parent,keys[i-1].id), y=root(parent,keys[i].id);
        if (x!=y) { parent[y]=x; --count; }
    }
    free(keys); free(parent); return count;
}
