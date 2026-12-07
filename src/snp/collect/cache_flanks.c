/* Second sketch-time pass. Only consensus-eligible anchors need flank votes.
   Phase observations are independent of anchor eligibility. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
#include "../../../klib/kseq.h"
#include "../../sketch_rearrange.h"
#include "../../kssdlib_hash.h"
KSEQ_INIT(gzFile, gzread)
static void die(const char *s){fprintf(stderr,"SNP cache: %s\n",s);exit(2);}
static int base(unsigned char c){
    switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}
}
static FILE *stream(const char *pre,const char *ext,const char *mode){
    size_t n=strlen(pre)+strlen(ext)+1;char *p=malloc(n);if(!p)die("path allocation");
    snprintf(p,n,"%s%s",pre,ext);FILE *f=fopen(p,mode);if(!f){perror(p);exit(2);}free(p);return f;
}
static FILE *out(const char *pre,const char *ext){return stream(pre,ext,"wbx");}
static void put(FILE *f,const void *p,size_t n){if(fwrite(p,1,n,f)!=n)die("short write");}
#include "dual_flank_counts.h"
#include "../events/phase_counts.h"
static void register_supported(const char *prefix){
    FILE *k=stream(prefix,".keys","rb"),*t=stream(prefix,".totals","rb"),*s=stream(prefix,".support","rb");
    uint64_t key;
    while(fread(&key,sizeof key,1,k)==1){
        uint32_t n,v[10];if(fread(&n,4,1,t)!=1||fread(v,4,10,s)!=10)die("incomplete counts");
        unsigned i=0;while(i<10 && 10ULL*v[i]>=9ULL*n)++i;
        if(n>=4 && i==10)fl_lookup(key>>20);
    }
    if(!feof(k)||ferror(k)||fgetc(t)!=EOF||fgetc(s)!=EOF||ferror(t)||ferror(s))die("invalid counts");
    fclose(k);fclose(t);fclose(s);
}
static fl_record *eligible(uint64_t ctx){
    if(!fl_ns)return NULL;
    size_t i=mix64(ctx)&(fl_ns-1);
    while(fl_slots[i]){fl_record *r=fl_rec+fl_slots[i]-1;if(r->ctx==ctx)return r;i=(i+1)&(fl_ns-1);}
    return NULL;
}
int main(int argc,char **argv){
    if(argc<4 || (strcmp(argv[1],"0")&&strcmp(argv[1],"4")))return 64;
    unsigned f=atoi(argv[1]);uint64_t mask=generate_coden_pattern64();
    uint32_t cutoff=UINT32_MAX>>f;register_supported(argv[2]);
    for(int i=3;i<argc;i++){
        gzFile fp=gzopen(argv[i],"rb");if(!fp)die("cannot open reads");gzbuffer(fp,4U<<20);
        kseq_t *r=kseq_init(fp);if(!r)die("reader allocation");int status;
        while((status=kseq_read(r))>=0){
            if(r->qual.l!=r->seq.l)die("expected FASTQ");
            fl_begin(r->seq.s,r->seq.l);ph_begin();uint64_t fw=0,rv=0;unsigned valid=0;
            for(size_t j=0;j<r->seq.l;j++){
                int b=base(r->seq.s[j]),q=(unsigned char)r->qual.s[j]-33;
                if(q<0||q>93)die("invalid quality");ph_base(b,q);
                if(b<0){fw=rv=valid=0;continue;}fw=(fw<<2)|b;rv=(rv>>2)|((uint64_t)(b^3)<<62);
                if(valid<32 && ++valid<32)continue;
                uint64_t x=fw&mask,y=rv&mask,w=x<y?fw:rv;
                if(x==y || (uint32_t)mix64(w&mask)>cutoff)continue;
                uint64_t ctx=reorder_unituple_by_coden_pattern64(w)>>20;
                fl_record *entry=eligible(ctx);if(entry)fl_vote_record(entry,(uint32_t)(j-31),x<y);
            }
        }
        int ze;gzerror(fp,&ze);if(status!=-1||(ze!=Z_OK&&ze!=Z_STREAM_END))die("invalid reads");
        kseq_destroy(r);if(gzclose(fp)!=Z_OK)die("input close");
    }
    fl_finish(argv[2],f);ph_finish(argv[2],f);return 0;
}
