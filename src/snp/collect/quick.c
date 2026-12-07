/* Count-only certificate for direct comparisons. No surrogate object is used
 * by the SNP estimator: it is used solely to upper-bound the routing score. */
#include <stdint.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
#include "../../../klib/kseq.h"
#include "../vendor/klib/ksort.h"
#include "../route/census.c"
#include "qc_bridge.h"
KSEQ_INIT(gzFile,gzread)
typedef struct {uint64_t key; uint32_t n;} qrec;
#define qkey(x) ((x).key)
KRADIX_SORT_INIT(quick,qrec,qkey,8)
static qrec *rec;
static void die(const char *s){fprintf(stderr,"quick: %s\n",s);exit(2);}
static FILE *out(const char *prefix,const char *suffix){
    size_t len=strlen(prefix)+strlen(suffix)+1;char *p=malloc(len);
    if(!p)die("path allocation");snprintf(p,len,"%s%s",prefix,suffix);
    FILE *f=fopen(p,"wbx");free(p);if(!f)die("output open");return f;
}
static void put(FILE *f,const void *v,size_t n){if(fwrite(v,1,n,f)!=n)die("output write");}
#include "unified_emit.h"
#include "quick_pack.h"
static void count_read_files(char **paths,int n,unsigned fold) {
    unsigned char lut[256];memset(lut,4,sizeof(lut));
    for(unsigned i=0;i<4;i++)lut[(unsigned)"ACGT"[i]]=lut[(unsigned)"acgt"[i]]=i;
    uint64_t mask=generate_coden_pattern64();uint32_t filter=UINT32_MAX>>fold;
    uint64_t numreads=0;
    for(int a=0;a<n;a++){
        gzFile f=gzopen(paths[a],"rb");if(!f)die("FASTQ open");gzbuffer(f,4u<<20);
        kseq_t *s=kseq_init(f);if(!s)die("reader allocation");int rc;
        while((rc=kseq_read(s))>=0){
            if(s->qual.l!=s->seq.l)die("FASTQ quality required");
            if(++numreads>UINT32_MAX || s->seq.l>(1u<<24))die("input capacity");
            uint64_t fw=0,rv=0;unsigned valid=0;
            for(size_t i=0;i<s->seq.l;i++){
                if((unsigned)((unsigned char)s->qual.s[i]-33)>93)die("invalid Phred+33");
                unsigned b=lut[(unsigned char)s->seq.s[i]];if(b==4){fw=rv=0;valid=0;continue;}
                fw=fw<<2|b;rv=rv>>2|(uint64_t)(b^3)<<62;
                if(valid<32 && ++valid<32)continue;
                uint64_t word=(fw&mask)<(rv&mask)?fw:rv;
                if(fold && (uint32_t)mix64(word&mask)>filter)continue;
                uint64_t key=reorder_unituple_by_coden_pattern64(word);
                ph_add(key);
            }
        }
        int e;gzerror(f,&e);if(rc!=-1||(e!=Z_OK&&e!=Z_STREAM_END))die("corrupt reads");
        kseq_destroy(s);if(gzclose(f)!=Z_OK)die("FASTQ close");
    }
}
int main(int argc,char **argv){
    if(argc<4 || (strcmp(argv[1],"0")&&strcmp(argv[1],"4")))return 64;
    unsigned fold=atoi(argv[1]);const char *prefix=argv[2];
    count_read_files(argv+3,argc-3,fold);
    extern void bin_add(uint32_t);extern void bin_headers(uint32_t[8],uint32_t[8]);
    for(size_t i=0;i<PH_NBUCKET;i++){
        ph_bin *b=ph_bins+i;ph_flush_bin(b);
        for(size_t j=0;j<b->size;j++){
            uint64_t w=b->words[j];uint32_t n=w>>PH_SUFFIX;if(n<2)continue;
            if(n==PH_NBUCKET-1)n+=ph_extra(((uint64_t)i<<PH_SUFFIX)|(w&PH_MASK),0);
            bin_add(n);
        }
    }
    uint32_t qc[8],gh[8];bin_headers(qc,gh);
    global_begin(prefix,gh);
    uint64_t *key=NULL;uint32_t *tot=NULL;float *q=NULL;size_t n=0,cap=0;
    /* Low five T's and high five A's form a self reverse-complement 10-mer. */
    const uint64_t pal=1023;
    if(rc(pal,10)!=pal)die("routing proof invariant");
    const size_t ns=PH_NBUCKET;
    for(size_t i=0;i<ns;i++){
        size_t used=get_bucket(i);
        if(used>1)radix_sort_quick(rec,rec+used);
        for(size_t j=0;j<used;){
            size_t k=j;uint64_t ctx=rec[j].key>>20,total=0;
            while(k<used && rec[k].key>>20==ctx)total+=rec[k++].n;
            global_emit(j,k,gh[6],gh[7]);
            if(total>=4){
                if(total>UINT32_MAX)die("context occurrence overflow");
                if(qc[4]==1){offer_probe(ctx,(uint32_t)total,fold);++n;j=k;continue;}
                if(n==cap){
                    cap=cap?cap*2:4096;key=realloc(key,cap*8);tot=realloc(tot,cap*4);q=realloc(q,cap*4);
                    if(!key||!q||!tot)die("route allocation");
                }
                key[n]=ctx<<20|pal;tot[n]=(uint32_t)total;q[n++]=1;
            }
            j=k;
        }
        free(rec);
    }
    global_close();
    capsule_result capsule;density_result density;
    observation *obs=calloc(SHADOW_CAP,sizeof(*obs));pair_record *pairs=calloc(PAIR_CAP,sizeof(*pairs));
    uint16_t *edges=calloc(SHADOW_CAP,sizeof(*edges));if(!obs||!pairs||!edges)die("routing workspace");
    if(qc[4]==1){
        memset(&density,0,sizeof density);memset(&capsule,0,sizeof capsule);capsule.paired_contexts=ntop;
        for(size_t i=0;i<ntop;i++)pairs[i]=(pair_record){top[i].ctx,top[i].count,0};
        qsort(pairs,ntop,sizeof(*pairs),pair_ctx_order);
    }else
    if(make_density_census(key,tot,q,n,1,fold,qc[4]==1,&capsule,obs,pairs,edges,&density))die("routing");
    FILE *p=out(prefix,".probe");uint64_t header[4]={UINT64_C(0x3150524f42454354),4,capsule.paired_contexts,20261130};
    put(p,header,sizeof header);for(size_t i=0;i<capsule.paired_contexts;i++){put(p,&pairs[i].ctx,8);put(p,&pairs[i].count,4);}
    if(fclose(p))die("probe close");
    p=out(prefix,".route.json");
    fprintf(p,"{\"fold\":%u,\"candidate_local\":%d,\"upper_bound_only\":true,\"supported\":%d,\"contexts\":%zu,\"edge_upper\":%llu}\n",
            fold,density.candidate_local,qc[4]==1,n,(unsigned long long)density.edges);
    if(fclose(p))die("routing close");
    free(key);free(tot);free(q);free(obs);free(pairs);free(edges);
    free(ph_ov);
    return 0;
}
