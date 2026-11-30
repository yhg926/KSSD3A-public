#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <omp.h>

typedef struct {
    uint32_t parent, parents, paths;
    uint8_t context_distance, object_distance, flip, reserved;
} result;
_Static_assert(sizeof(result)==16,"fixed output layout");
static uint64_t *keys;
static uint32_t *counts,*next[3],*heads[3];
static uint8_t *palindromic;
static const unsigned start[3]={0,14,28};
static const uint32_t mask[3]={16383,16383,65535};
static void fail(const char *s){fprintf(stderr,"%s\n",s);exit(2);}
static void *readfile(const char *path,size_t unit,size_t *n,int empty){
    struct stat st;
    if(stat(path,&st)||st.st_size<0||(!empty&&!st.st_size)||(size_t)st.st_size%unit)fail("invalid input size");
    *n=(size_t)st.st_size/unit;
    void *p=malloc(st.st_size?(size_t)st.st_size:1);if(!p)fail("allocation");
    FILE *f=fopen(path,"rb");if(!f||fread(p,unit,*n,f)!=*n||fclose(f))fail("input read");
    return p;
}
static uint64_t reverse(uint64_t x,unsigned length){
    uint64_t out=0;for(unsigned j=0;j<length;j++){out=(out<<2)|((x&3)^3);x>>=2;}return out;
}
static unsigned hamming(uint64_t x,uint64_t y){
    uint64_t z=x^y;return (unsigned)__builtin_popcountll((z|(z>>1))&UINT64_C(0x55555555555));
}
static uint32_t signature(uint64_t ctx,unsigned b){return (ctx>>start[b])&mask[b];}
static int count_order(const void *a,const void *b){
    uint32_t i=*(const uint32_t *)a,j=*(const uint32_t *)b;
    if(counts[i]!=counts[j])return counts[i]<counts[j]?-1:1;
    return (i>j)-(i<j);
}
int main(int argc,char **argv){
    if(argc!=5){fprintf(stderr,"usage: neighbors keys.u64 counts.u32 sorted_queries.u32 output.bin\n");return 64;}
    uint16_t endian=1;if(*(unsigned char*)&endian!=1)fail("little endian required");
    size_t n,nc,nq;keys=readfile(argv[1],8,&n,0);counts=readfile(argv[2],4,&nc,0);
    uint32_t *queries=readfile(argv[3],4,&nq,1);
    if(n!=nc||n>=UINT32_MAX||nq>n||nq>SIZE_MAX/sizeof(result))fail("input count/size mismatch");
    for(size_t q=0;q<nq;q++)if(queries[q]>=n||(q&&queries[q]<=queries[q-1]))fail("queries must be sorted unique valid indexes");
    palindromic=malloc(n);if(!palindromic)fail("orientation allocation");
    for(size_t i=0;i<n;i++){
        uint64_t ctx=keys[i]>>20;palindromic[i]=(ctx==reverse(ctx,22));
        if(!counts[i]||(i&&ctx<=(keys[i-1]>>20))||ctx>reverse(ctx,22))fail("invalid sorted canonical contexts/counts");
    }
    uint32_t *order=malloc(n*sizeof(*order));if(!order)fail("count order allocation");
    for(size_t i=0;i<n;i++)order[i]=(uint32_t)i;
    qsort(order,n,sizeof(*order),count_order);
    for(unsigned b=0;b<3;b++){
        heads[b]=calloc((size_t)mask[b]+1,4);next[b]=calloc(n,4);if(!heads[b]||!next[b])fail("index allocation");
        /* Ascending insertion makes each linked bucket count-descending. */
        for(size_t k=0;k<n;k++){uint32_t i=order[k],s=signature(keys[i]>>20,b);next[b][i]=heads[b][s];heads[b][s]=i+1;}
    }
    free(order);
    result *out=calloc(nq?nq:1,sizeof(result));if(!out)fail("output allocation");
    #pragma omp parallel num_threads(2)
    {
        uint32_t *seen=calloc(n,4);if(!seen)fail("thread allocation");
        #pragma omp for schedule(static)
        for(size_t qi=0;qi<nq;qi++){
            size_t i=queries[qi];result r={UINT32_MAX,0,0,255,255,0,0};
            uint64_t ctx=keys[i]>>20,rev=reverse(ctx,22);
            if(palindromic[i]){out[qi]=r;continue;}
            for(unsigned flip=0;flip<2;flip++){
                uint64_t q=flip?rev:ctx;
                for(unsigned b=0;b<3;b++){
                    for(uint32_t j1=heads[b][signature(q,b)];j1;j1=next[b][j1-1]){
                        uint32_t j=j1-1;uint64_t parent_ctx=keys[j]>>20;
                        if(counts[j]<=counts[i])break;
                        if(palindromic[j])continue;
                        unsigned earlier=0;
                        for(unsigned k=0;k<b;k++)if(signature(q,k)==signature(parent_ctx,k)){earlier=1;break;}
                        if(earlier)continue;
                        unsigned d=hamming(q,parent_ctx);if(d>2)continue;
                        ++r.paths;
                        if(seen[j]!=(uint32_t)qi+1){++r.parents;seen[j]=(uint32_t)qi+1;}
                        if(r.parent==UINT32_MAX||counts[j]>counts[r.parent]||
                           (counts[j]==counts[r.parent]&&(d<r.context_distance||
                           (d==r.context_distance&&(j<r.parent||(j==r.parent&&flip<r.flip)))))){
                            r.parent=j;r.context_distance=d;r.flip=flip;
                            uint64_t obj=keys[j]&0xfffff;if(flip)obj=reverse(obj,10);
                            r.object_distance=hamming(keys[i]&0xfffff,obj);
                        }
                    }
                }
            }
            out[qi]=r;
        }
        free(seen);
    }
    FILE *f=fopen(argv[4],"wb");if(!f||fwrite(out,sizeof(result),nq,f)!=nq||fclose(f))fail("output write");
    for(unsigned b=0;b<3;b++){free(heads[b]);free(next[b]);}
    free(out);free(queries);free(keys);free(counts);free(palindromic);return 0;
}
