#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {uint64_t a,b; unsigned base,id;} key;
static void fail(const char *s){fprintf(stderr,"%s\n",s);exit(2);}
static uint64_t word(const char *s){
    if(strlen(s)!=16)fail("hex width");
    for(unsigned i=0;i<16;i++)if(!((s[i]>='0'&&s[i]<='9')||(s[i]>='a'&&s[i]<='f')))fail("hex character");
    errno=0;char *end;uint64_t x=strtoull(s,&end,16);if(errno||*end)fail("hex overflow");return x;
}
static unsigned number(const char *s){
    if(!*s)fail("empty number");
    for(const char *p=s;*p;p++)if(*p<'0'||*p>'9')fail("invalid number");
    errno=0;char *end;unsigned long n=strtoul(s,&end,10);
    if(errno||*end||n>1000000)fail("number overflow");
    return (unsigned)n;
}
static uint64_t encode32(const unsigned char *s,int reverse){
    uint64_t value=0;
    for(unsigned i=0;i<32;i++)value=(value<<2)|(reverse?(s[31-i]^3):s[i]);
    return value;
}
static key window_key(const unsigned char *a,const unsigned char *b,unsigned pos,unsigned id){
    uint64_t aa=encode32(a,0),bb=encode32(b,0),ra=encode32(a,1),rb=encode32(b,1);
    if(aa>bb){uint64_t t=aa;aa=bb;bb=t;}
    if(ra>rb){uint64_t t=ra;ra=rb;rb=t;}
    unsigned reverse_pos=31-pos;
    if(ra<aa||(ra==aa&&(rb<bb||(rb==bb&&reverse_pos<pos))))
        return (key){ra,rb,reverse_pos,id};
    return (key){aa,bb,pos,id};
}
static void unpack63(uint64_t a,uint64_t b,unsigned char *seq){
    for(unsigned i=0;i<32;i++)seq[i]=(a>>(2*(31-i)))&3;
    for(unsigned i=0;i<31;i++)seq[32+i]=(b>>(2*(30-i)))&3;
}
static int cmp(const void *av,const void *bv){
    const key *a=av,*b=bv;
    if(a->a!=b->a)return a->a<b->a?-1:1;
    if(a->b!=b->b)return a->b<b->b?-1:1;
    if(a->base!=b->base)return a->base<b->base?-1:1;
    return a->id<b->id?-1:a->id>b->id;
}
static int same(key a,key b){return a.a==b.a&&a.b==b.b&&a.base==b.base;}
static unsigned root(unsigned *parent,unsigned a){
    while(parent[a]!=a){parent[a]=parent[parent[a]];a=parent[a];}return a;
}
int main(int argc,char **argv){
    if(argc!=3){fprintf(stderr,"usage: link_windows input.tsv output.tsv\n");return 64;}
    FILE *in=fopen(argv[1],"r");if(!in)fail("input open");
    char *line=NULL;size_t cap=0;ssize_t n=getline(&line,&cap,in);
    if(n<0||strcmp(line,"event\tA0\tA1\tB0\tB1\tkeep\n"))fail("input header");
    unsigned total=0,retained=0,capacity=1024;
    key *keys=malloc(10*capacity*sizeof(*keys));unsigned char *keep=malloc(capacity);
    if(!keys||!keep)fail("allocation");
    while((n=getline(&line,&cap,in))>=0){
        if(n>256||n<1||line[n-1]!='\n'||total>=1000000)fail("input size/cap");
        if(total==capacity){capacity*=2;
            key *next=realloc(keys,10*capacity*sizeof(*keys));if(!next)fail("key allocation");keys=next;
            unsigned char *k=realloc(keep,capacity);if(!k)fail("keep allocation");keep=k;
        }
        line[n-1]=0;char *p,*save,*f[7];unsigned nf=0;
        for(p=strtok_r(line,"\t",&save);p;p=strtok_r(NULL,"\t",&save)){
            if(nf==7)fail("field count");
            f[nf++]=p;
        }
        if(nf!=6||number(f[0])!=total)fail("field count/order");
        uint64_t a=word(f[1]),b=word(f[2]),c=word(f[3]),d=word(f[4]);
        unsigned yes=number(f[5]);if(yes>1||(b>>62)||(d>>62)||(a&3)==(c&3))fail("event invariant");
        keep[total]=yes;
        if(yes){
            unsigned char aa[63],bb[63];unpack63(a,b,aa);unpack63(c,d,bb);
            for(unsigned j=0;j<10;j++){
                unsigned pos=2+3*j,start=31-pos;
                keys[10*retained+j]=window_key(aa+start,bb+start,pos,total);
            }
            retained++;
        }
        total++;
    }
    if(ferror(in)||fclose(in))fail("input completion");
    free(line);
    unsigned *parent=malloc((total?total:1)*sizeof(*parent));
    unsigned *sizes=calloc(total?total:1,sizeof(*sizes)),*labels=malloc((total?total:1)*sizeof(*labels));
    if(!parent||!sizes||!labels)fail("union allocation");
    for(unsigned i=0;i<total;i++){parent[i]=labels[i]=i;sizes[i]=1;}
    qsort(keys,10*retained,sizeof(*keys),cmp);
    for(unsigned i=1;i<10*retained;i++)if(same(keys[i-1],keys[i])){
        unsigned a=root(parent,keys[i-1].id),b=root(parent,keys[i].id);
        if(a!=b){if(sizes[a]<sizes[b]){unsigned t=a;a=b;b=t;}parent[b]=a;sizes[a]+=sizes[b];
            if(labels[b]<labels[a])labels[a]=labels[b];}
    }
    FILE *out=fopen(argv[2],"wx");if(!out)fail("output exists/open");
    if(fputs("event\tkeep\tcomponent\tcomponent_size\n",out)==EOF)fail("header write");
    unsigned components=0;
    for(unsigned i=0;i<total;i++){
        if(!keep[i]){if(fprintf(out,"%u\t0\t-1\t0\n",i)<0)fail("write");continue;}
        unsigned r=root(parent,i);components+=labels[r]==i;
        if(fprintf(out,"%u\t1\t%u\t%u\n",i,labels[r],sizes[r])<0)fail("write");
    }
    if(fclose(out))fail("output close");
    printf("{\"events\":%u,\"retained\":%u,\"components\":%u}\n",total,retained,components);
    free(keys);free(keep);free(parent);free(sizes);free(labels);return 0;
}
