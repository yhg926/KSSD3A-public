#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <omp.h>
#include "../vendor/edlib/edlib.h"

typedef struct {
    uint32_t parent;
    uint8_t distance,flip,ungapped,reserved,clips[4];
    uint32_t candidate_checks;
    uint64_t qgram_passes,align_calls;
} output;
_Static_assert(sizeof(output)==32,"fixed little-endian layout");
static uint64_t *keys,*packed,(*grams)[4];
static uint32_t *counts,*bucket[4],*offsets[4];
static uint8_t *eligible,*pal,*excess;
static const unsigned POS[4]={3,9,16,22},LEN[4]={6,7,6,7};
static uint8_t clips[37][4];
static size_t n;

static void fail(const char *s){fprintf(stderr,"%s\n",s);exit(2);}
static void *allocate(size_t s){void *p=malloc(s);if(!p)fail("allocation");return p;}
static void *readfile(const char *path,size_t unit,size_t *number){
    struct stat s;if(stat(path,&s)||s.st_size<=0||(size_t)s.st_size%unit)fail("invalid input size");
    *number=(size_t)s.st_size/unit;void *p=allocate((size_t)s.st_size);FILE *f=fopen(path,"rb");
    if(!f||fread(p,unit,*number,f)!=*number||fclose(f))fail("input read");
    return p;
}
static uint64_t reverse(uint64_t x,unsigned length){
    uint64_t y=0;for(unsigned i=0;i<length;i++){y=(y<<2)|((x&3)^3);x>>=2;}return y;
}
static uint64_t unpack(uint64_t key){
    uint64_t ctx=key>>20,obj=key&0xfffff,value=0;
    for(unsigned j=0;j<10;j++){value|=((ctx>>(4*j))&15)<<(6*j);value|=((obj>>(2*j))&3)<<(6*j+4);}
    return value|((ctx>>40)<<60);
}
static void decode(uint64_t value,char *s){for(unsigned j=0;j<32;j++)s[j]="ACGT"[(value>>(2*(31-j)))&3];}
static unsigned seed(uint64_t value,unsigned pos,unsigned length){return (value>>(2*(32-pos-length)))&((1u<<(2*length))-1);}
static unsigned qgrams(uint64_t value,uint64_t *bits){
    memset(bits,0,32);
    for(unsigned j=0;j<29;j++){unsigned q=seed(value,j,4);bits[q>>6]|=UINT64_C(1)<<(q&63);}
    unsigned distinct=0;for(unsigned j=0;j<4;j++)distinct+=(unsigned)__builtin_popcountll(bits[j]);return 29-distinct;
}
static int order_count(const void *aa,const void *bb){
    uint32_t a=*(const uint32_t*)aa,b=*(const uint32_t*)bb;
    if(counts[a]!=counts[b])return counts[a]>counts[b]?-1:1;
    return (a>b)-(a<b);
}
static void initialize_clips(void){
    unsigned sides[7][2]={{0,0},{1,0},{2,0},{3,0},{0,1},{0,2},{0,3}};unsigned number=0;
    for(unsigned l=0;l<7;l++)for(unsigned r=0;r<7;r++){
        unsigned a=sides[l][0],b=sides[l][1],x=sides[r][0],y=sides[r][1];
        if(a+x>3||b+y>3)continue;
        clips[number][0]=a;clips[number][1]=b;clips[number][2]=x;clips[number][3]=y;number++;
    }
    if(number!=37)fail("clip enumeration");
}
/* Ordinary genomic offsets are not evidence of an indel error. */
static int ordinary_shift(uint64_t q,uint64_t p){
    for(unsigned s=4;s<=6;s++){
        uint64_t mask=(UINT64_C(1)<<(64-2*s))-1;
        if((q&mask)==(p>>(2*s))||(p&mask)==(q>>(2*s)))return 1;
    }
    return 0;
}
static unsigned ungapped(const char *q,const char *p){
    unsigned best=32;
    for(int shift=-3;shift<=3;shift++){
        unsigned a=shift>0?(unsigned)shift:0,b=shift<0?(unsigned)-shift:0,len=32-a-b,h=0;
        for(unsigned j=0;j<len;j++)h+=(q[a+j]!=p[b+j]);
        if(h<best)best=h;
    }
    return best;
}
static int distance(const char *q,int nq,const char *p,int np,int limit,uint64_t *calls){
    if(abs(nq-np)>limit)return -1;
    ++*calls;EdlibAlignResult result=edlibAlign(q,nq,p,np,edlibNewAlignConfig(limit,EDLIB_MODE_NW,EDLIB_TASK_DISTANCE,NULL,0));
    if(result.status!=EDLIB_STATUS_OK)fail("edlib status");
    int d=result.editDistance;edlibFreeAlignResult(result);return d;
}
static unsigned endpoint(const char *q,const char *p,unsigned limit,uint8_t *chosen,uint64_t *calls){
    unsigned best=255;
    for(unsigned i=0;i<37;i++){
        unsigned a=clips[i][0],b=clips[i][1],x=clips[i][2],y=clips[i][3];
        unsigned boundary=(q[a]!=p[b])+(q[31-x]!=p[31-y]);
        unsigned cap=best==255?limit:best-1;
        if(boundary>cap)continue;
        int d=distance(q+a+1,(int)(30-a-x),p+b+1,(int)(30-b-y),(int)(cap-boundary),calls);
        if(d<0)continue;
        best=boundary+(unsigned)d;memcpy(chosen,clips[i],4);
        if(best<=1)break;
    }
    return best;
}

int main(int argc,char **argv){
    if(argc!=6){fprintf(stderr,"usage: end_neighbors keys.u64 totals.u32 queries.u32 eligible.u8 output.bin\n");return 64;}
    uint16_t endian=1;if(*(uint8_t*)&endian!=1)fail("little endian required");initialize_clips();
    double started=omp_get_wtime();size_t nc,nq,ne;
    keys=readfile(argv[1],8,&n);counts=readfile(argv[2],4,&nc);uint32_t *queries=readfile(argv[3],4,&nq);eligible=readfile(argv[4],1,&ne);
    if(n!=nc||n!=ne||n>UINT32_MAX/2||nq>=UINT32_MAX||n>SIZE_MAX/32)fail("input size mismatch");
    packed=allocate(n*8);pal=allocate(n);excess=allocate(n);grams=calloc(n,32);if(!grams)fail("qgram allocation");
    size_t parents=0;
    for(size_t i=0;i<n;i++){
        uint64_t ctx=keys[i]>>20,rev=reverse(ctx,22);
        if(!counts[i]||eligible[i]>1||ctx>rev||(i&&ctx<=(keys[i-1]>>20)))fail("invalid canonical contexts/counts/mask");
        packed[i]=unpack(keys[i]);pal[i]=(ctx==rev);excess[i]=0;
        if(eligible[i]&&!pal[i]){parents++;excess[i]=(uint8_t)qgrams(packed[i],grams[i]);}
    }
    for(size_t i=0;i<nq;i++)if(queries[i]>=n)fail("query out of range");
    #pragma omp parallel for num_threads(2) schedule(static)
    for(unsigned b=0;b<4;b++){
        unsigned size=1u<<(2*LEN[b]);offsets[b]=calloc(size+1,4);bucket[b]=allocate((parents?parents:1)*4);
        if(!offsets[b])fail("index allocation");
        for(size_t i=0;i<n;i++)if(eligible[i]&&!pal[i])offsets[b][seed(packed[i],POS[b],LEN[b])+1]++;
        for(unsigned s=1;s<=size;s++)offsets[b][s]+=offsets[b][s-1];
        uint32_t *cursor=allocate(size*4);memcpy(cursor,offsets[b],size*4);
        for(size_t i=0;i<n;i++)if(eligible[i]&&!pal[i])bucket[b][cursor[seed(packed[i],POS[b],LEN[b])]++]=(uint32_t)i;
        free(cursor);for(unsigned s=0;s<size;s++)qsort(bucket[b]+offsets[b][s],offsets[b][s+1]-offsets[b][s],4,order_count);
    }
    double indexed=omp_get_wtime();output *out=calloc(nq,sizeof(output));if(!out)fail("output allocation");
    #pragma omp parallel num_threads(2)
    {
        uint32_t *seen=calloc(n,4);uint8_t *state=allocate(n);if(!seen)fail("visited allocation");
        #pragma omp for schedule(dynamic,16)
        for(size_t qi=0;qi<nq;qi++){
            uint32_t i=queries[qi],epoch=(uint32_t)qi+1;
            output row={.parent=UINT32_MAX,.distance=255,.flip=255,.ungapped=255,.clips={255,255,255,255}};
            if(pal[i]){out[qi]=row;continue;}
            for(unsigned flip=0;flip<2;flip++){
                uint64_t qp=flip?reverse(packed[i],32):packed[i],qbits[4];unsigned qe=qgrams(qp,qbits);char qseq[32];decode(qp,qseq);
                for(unsigned b=0;b<4;b++)for(int delta=-6;delta<=6;delta++){
                    int pos=(int)POS[b]+delta;if(pos<0||pos>(int)(32-LEN[b]))continue;
                    unsigned s=seed(qp,(unsigned)pos,LEN[b]);
                    for(uint32_t at=offsets[b][s];at<offsets[b][s+1];at++){
                        uint32_t j=bucket[b][at];
                        if(counts[j]<=counts[i]||(row.parent!=UINT32_MAX&&counts[j]<counts[row.parent]))break;
                        if(seen[j]!=epoch){seen[j]=epoch;state[j]=0;}
                        if(state[j]&(1u<<flip))continue;
                        state[j]|=(uint8_t)(1u<<flip);
                        if(row.parent!=UINT32_MAX&&counts[j]==counts[row.parent]&&row.distance==1&&
                           (j>row.parent||(j==row.parent&&flip>=row.flip)))continue;
                        ++row.candidate_checks;
                        unsigned upper=qe<excess[j]?qe:excess[j];
                        for(unsigned t=0;t<4;t++)upper+=(unsigned)__builtin_popcountll(qbits[t]&grams[j][t]);
                        if(upper<14)continue;
                        ++row.qgram_passes;
                        if(ordinary_shift(qp,packed[j]))continue;
                        char pseq[32];decode(packed[j],pseq);unsigned un=ungapped(qseq,pseq);if(!un)continue;
                        if(distance(qseq,32,pseq,32,9,&row.align_calls)<0)continue;
                        unsigned limit=un>3?3:un-1;
                        if(row.parent!=UINT32_MAX&&counts[j]==counts[row.parent]&&row.distance<limit)limit=row.distance;
                        uint8_t which[4];unsigned d=endpoint(qseq,pseq,limit,which,&row.align_calls);if(d==255)continue;
                        if(d==0)fail("zero score must have ungapped equivalent");
                        if(row.parent==UINT32_MAX||counts[j]>counts[row.parent]||
                           (counts[j]==counts[row.parent]&&(d<row.distance||
                           (d==row.distance&&(j<row.parent||(j==row.parent&&flip<row.flip)))))){
                            row.parent=j;row.distance=(uint8_t)d;row.flip=(uint8_t)flip;row.ungapped=(uint8_t)un;memcpy(row.clips,which,4);
                        }
                    }
                }
            }
            out[qi]=row;
        }
        free(seen);free(state);
    }
    FILE *f=fopen(argv[5],"wb");if(!f||fwrite(out,sizeof(output),nq,f)!=nq||fclose(f))fail("output write");
    size_t found=0;uint64_t candidates=0,passes=0,calls=0;
    for(size_t i=0;i<nq;i++){found+=out[i].parent!=UINT32_MAX;candidates+=out[i].candidate_checks;passes+=out[i].qgram_passes;calls+=out[i].align_calls;}
    fprintf(stderr,"{\"contexts\":%zu,\"eligible_parents\":%zu,\"queries\":%zu,\"found\":%zu,\"candidate_checks\":%llu,\"qgram_passes\":%llu,\"align_calls\":%llu,\"index_seconds\":%.6f,\"query_seconds\":%.6f}\n",n,parents,nq,found,(unsigned long long)candidates,(unsigned long long)passes,(unsigned long long)calls,indexed-started,omp_get_wtime()-indexed);
    for(unsigned b=0;b<4;b++){free(offsets[b]);free(bucket[b]);}
    free(out);free(keys);free(counts);free(queries);free(eligible);free(pal);free(excess);free(grams);free(packed);return 0;
}
