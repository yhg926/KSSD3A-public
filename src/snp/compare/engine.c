#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

typedef struct {
    size_t n;
    const uint64_t *keys;
    const uint32_t *total, *support;
    const uint8_t *base, *endpoint, *quality;
} amp_sample;
typedef struct { uint32_t a,b; uint8_t multiplicity,kind; uint16_t reserved; } amp_event;
typedef struct { amp_event *data; size_t n,capacity; } amp_events;
int nearest(const uint64_t *,size_t,const uint64_t *,size_t,int64_t *,uint8_t *,uint8_t *,uint64_t,uint64_t *);

static int valid(const amp_sample *s) {
    if(!s||s->n>UINT32_MAX)return 1;
    if(s->n&&(!s->keys||!s->total||!s->support||!s->base||!s->endpoint||!s->quality))return 1;
    for(size_t i=0;i<s->n;i++){
        if(s->total[i]<4||s->base[i]>1||s->endpoint[i]>2||s->quality[i]>3)return 1;
        if(i&&(s->keys[i-1]>>20)>=(s->keys[i]>>20))return 1;
        for(unsigned p=0;p<10;p++)if(s->support[10*i+p]>s->total[i])return 1;
    }
    return 0;
}
static int push(amp_events *v,uint32_t a,uint32_t b,unsigned m,unsigned kind) {
    if(v->n==v->capacity){
        size_t cap=v->capacity?v->capacity*2:128;
        if(cap<v->capacity||cap>SIZE_MAX/sizeof(*v->data))return 2;
        void *p=realloc(v->data,cap*sizeof(*v->data));if(!p)return 2;
        v->data=p;v->capacity=cap;
    }
    v->data[v->n++]=(amp_event){a,b,(uint8_t)m,(uint8_t)kind,0};return 0;
}
void amp_free(amp_events *v) { if(v){free(v->data);memset(v,0,sizeof(*v));} }
static int callable(const amp_sample *s,size_t i,unsigned p) {
    return UINT64_C(10)*s->support[10*i+p]>=UINT64_C(9)*s->total[i];
}
static int exact(const amp_sample *a,const amp_sample *b,const uint8_t *ma,const uint8_t *mb,amp_events *out) {
    size_t i=0,j=0;
    while(i<a->n&&j<b->n){
        uint64_t x=a->keys[i]>>20,y=b->keys[j]>>20;
        if(x<y){i++;continue;}if(y<x){j++;continue;}
        if(ma[i]&&mb[j]){
            uint64_t delta=a->keys[i]^b->keys[j];unsigned m=0;
            for(unsigned p=0;p<10;p++)m+=((delta>>(2*p))&3)&&callable(a,i,p)&&callable(b,j,p);
            if(m){int e=push(out,(uint32_t)i,(uint32_t)j,m,0);if(e)return e;}
        }
        i++;j++;
    }
    return 0;
}
int amp_exact_queries(const amp_sample *a,const amp_sample *b,amp_events *out) {
    if(!out||out->data||out->n||out->capacity||valid(a)||valid(b))return 1;
    int e=exact(a,b,a->base,b->base,out);if(e)amp_free(out);return e;
}
static uint64_t unpack(uint64_t key) {
    uint64_t ctx=key>>20,obj=key&UINT64_C(0xfffff),word=0;
    for(int p=31;p>=0;p--){
        uint64_t base;
        if(p%3==2){base=obj&3;obj>>=2;}else{base=ctx&3;ctx>>=2;}
        word|=base<<(2*(31-p));
    }
    return word;
}
static uint64_t reverse(uint64_t w) {
    uint64_t out=0;for(int i=0;i<32;i++){out=(out<<2)|((w&3)^3);w>>=2;}return out;
}
static void *alloc(size_t n,size_t size) {
    if(n&&size>SIZE_MAX/n)return NULL;
    return calloc(n?n:1,size);
}
int amp_propose(const amp_sample *a,const amp_sample *b,amp_events *out,uint64_t *seed_hits) {
    if(!out||out->data||out->n||out->capacity||!seed_hits||valid(a)||valid(b))return 1;
    int error=0; amp_events queries={0};
    uint8_t *ma=alloc(a->n,1),*mb=alloc(b->n,1),*ar=NULL,*br=NULL,*ad=NULL,*bd=NULL;
    uint32_t *ia=NULL,*ib=NULL;uint64_t *wa=NULL,*wb=NULL;int64_t *ab=NULL,*ba=NULL;
    if(!ma||!mb){error=2;goto done;}
    if(a->n)memcpy(ma,a->base,a->n);
    if(b->n)memcpy(mb,b->base,b->n);
    error=exact(a,b,ma,mb,&queries);if(error)goto done;
    for(size_t k=0;k<queries.n;k++){
        amp_event e=queries.data[k];
        if(a->endpoint[e.a]==2||b->endpoint[e.b]==2){error=4;goto done;}
        ma[e.a]&=a->endpoint[e.a];mb[e.b]&=b->endpoint[e.b];
    }
    error=exact(a,b,ma,mb,out);if(error)goto done;
    /* Remove shared contexts before requiring whole-object callability. */
    for(size_t i=0,j=0;i<a->n&&j<b->n;){
        uint64_t x=a->keys[i]>>20,y=b->keys[j]>>20;
        if(x<y){i++;continue;}if(y<x){j++;continue;}
        if(ma[i]&&mb[j])ma[i]=mb[j]=0;
        i++;j++;
    }
    size_t na=0,nb=0;
    for(size_t i=0;i<a->n;i++){
        for(unsigned p=0;p<10;p++)ma[i]&=callable(a,i,p);
        na+=ma[i];
    }
    for(size_t i=0;i<b->n;i++){
        for(unsigned p=0;p<10;p++)mb[i]&=callable(b,i,p);
        nb+=mb[i];
    }
    ia=alloc(na,4);ib=alloc(nb,4);wa=alloc(na,8);wb=alloc(nb,8);
    ab=alloc(na,8);ba=alloc(nb,8);ar=alloc(na,1);br=alloc(nb,1);ad=alloc(na,1);bd=alloc(nb,1);
    if(!ia||!ib||!wa||!wb||!ab||!ba||!ar||!br||!ad||!bd){error=2;goto done;}
    for(size_t i=0,k=0;i<a->n;i++)if(ma[i]){ia[k]=(uint32_t)i;wa[k++]=unpack(a->keys[i]);}
    for(size_t i=0,k=0;i<b->n;i++)if(mb[i]){ib[k]=(uint32_t)i;wb[k++]=unpack(b->keys[i]);}
    uint64_t ah,bh;
    error=nearest(wa,na,wb,nb,ab,ad,ar,50000000,&ah);if(error)goto done;
    error=nearest(wb,nb,wa,na,ba,bd,br,50000000,&bh);if(error)goto done;
    *seed_hits=ah+bh;
    for(size_t i=0;i<na;i++)if(ab[i]>=0){
        size_t j=(size_t)ab[i];
        if(j>=nb){error=1;goto done;}if(ba[j]!=(int64_t)i)continue;
        if(ad[i]!=bd[j]||ar[i]!=br[j]){error=1;goto done;}
        uint64_t delta=wa[i]^(ar[i]?reverse(wb[j]):wb[j]);unsigned obj=0;
        for(unsigned p=2;p<32;p+=3)obj+=((delta>>(2*(31-p)))&3)!=0;
        if(!obj)continue;
        if(ad[i]!=2||obj!=1){error=1;goto done;}
        error=push(out,ia[i],ib[j],1,1);if(error)goto done;
    }
done:
    amp_free(&queries);free(ma);free(mb);free(ia);free(ib);free(wa);free(wb);
    free(ab);free(ba);free(ar);free(br);free(ad);free(bd);
    if(error)amp_free(out);
    return error;
}
/* counts: exact positions, quality-exact positions, proposed/guarded/quality rescue. */
int amp_reduce(const amp_sample *a,const amp_sample *b,const amp_events *events,uint64_t counts[5],double *estimate) {
    if(!events||!counts||!estimate||valid(a)||valid(b)||(events->n&&!events->data))return 1;
    memset(counts,0,5*sizeof(*counts));
    for(size_t k=0;k<events->n;k++){
        amp_event e=events->data[k];
        if(e.a>=a->n||e.b>=b->n||!e.multiplicity||e.multiplicity>10||e.kind>1||e.reserved)return 1;
        if(!e.kind){
            counts[0]+=e.multiplicity;
            if(a->quality[e.a]==3||b->quality[e.b]==3)return 5;
            if(a->quality[e.a]&&b->quality[e.b])counts[1]+=e.multiplicity;
        }else{
            if(e.multiplicity!=1)return 1;
            counts[2]++;
            if(a->endpoint[e.a]==2||b->endpoint[e.b]==2)return 4;
            if(!a->endpoint[e.a]||!b->endpoint[e.b])continue;
            counts[3]++;
            if(a->quality[e.a]==3||b->quality[e.b]==3)return 5;
            if(a->quality[e.a]&&b->quality[e.b])counts[4]++;
        }
    }
    *estimate=(double)(counts[1]+counts[4])/10.;return 0;
}
