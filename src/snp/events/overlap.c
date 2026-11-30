#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#define MAX_EVENTS 100000
typedef struct { uint64_t a,b,c1,c2; unsigned p; } signature;

static uint64_t reverse(uint64_t word) {
    uint64_t result=0;
    for(unsigned i=0;i<32;++i){result=(result<<2)|((word&3)^3);word>>=2;}
    return result;
}
static uint64_t context(uint64_t word) {
    uint64_t mask=0;
    for(unsigned i=0;i<32;++i)if(i%3!=2)mask|=UINT64_C(3)<<(2*(31-i));
    uint64_t a=word&mask,b=reverse(word)&mask;
    return a<b?a:b;
}
static int compare(const void *av,const void *bv) {
    const signature *a=av,*b=bv;
    if(a->a!=b->a)return a->a>b->a?1:-1;
    if(a->b!=b->b)return a->b>b->b?1:-1;
    if(a->p!=b->p)return a->p>b->p?1:-1;
    return 0;
}

/* Supports existing position units; it never merges them into SNP counts. */
int overlap_support(size_t n,const uint64_t *a,const uint64_t *b,
                    const uint8_t *pos,uint8_t *supported) {
    if(n>MAX_EVENTS || (n&&(!a||!b||!pos||!supported)))return 1;
    for(size_t i=0;i<n;++i) {
        if(pos[i]>=32 || pos[i]%3!=2 ||
           ((a[i]>>(2*(31-pos[i])))&3)==((b[i]>>(2*(31-pos[i])))&3) ||
           context(a[i])!=context(b[i]))return 2;
    }
    if(!n)return 0;
    signature *s=malloc(2*n*sizeof(*s));
    uint64_t *ctx=malloc(n*sizeof(*ctx));
    if(!s||!ctx){free(s);free(ctx);return 3;}
    for(size_t i=0;i<n;++i)ctx[i]=context(a[i]);
    memset(supported,0,n);
    for(unsigned shift=3;shift<=15;shift+=3) {
        unsigned k=32-shift;size_t count=0;
        for(size_t i=0;i<n;++i)for(unsigned rev=0;rev<2;++rev) {
            unsigned p=rev?31-pos[i]:pos[i];
            if(p>=k)continue;
            uint64_t x=rev?reverse(a[i]):a[i],y=rev?reverse(b[i]):b[i];
            s[count++]=(signature){x>>(2*shift),y>>(2*shift),ctx[i],ctx[i],p};
        }
        qsort(s,count,sizeof(*s),compare);
        size_t groups=0;
        for(size_t first=0;first<count;) {
            size_t last=first+1;signature value=s[first];
            while(last<count&&!compare(s+first,s+last)) {
                if(s[last].c1!=value.c1)value.c2=s[last].c1;
                ++last;
            }
            s[groups++]=value;first=last;
        }
        uint64_t mask=(UINT64_C(1)<<(2*k))-1;
        for(size_t i=0;i<n;++i)for(unsigned rev=0;rev<2;++rev) {
            unsigned p=rev?31-pos[i]:pos[i];
            if(p<shift)continue;
            uint64_t x=rev?reverse(a[i]):a[i],y=rev?reverse(b[i]):b[i];
            signature query={x&mask,y&mask,0,0,p-shift};
            signature *found=bsearch(&query,s,groups,sizeof(*s),compare);
            if(found&&(found->c1!=ctx[i]||found->c2!=ctx[i]))supported[i]=1;
        }
    }
    free(ctx);free(s);return 0;
}
