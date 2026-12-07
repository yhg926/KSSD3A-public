#include "census.c"
#include <stdio.h>
#include <sys/stat.h>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
typedef struct { void *p;size_t n; } mapped;
static void route_die(const char *s){fprintf(stderr,"routing: %s\n",s);exit(2);}
static char *route_path(const char *prefix,const char *suffix){
    size_t n=strlen(prefix)+strlen(suffix)+1;char *p=malloc(n);if(!p)route_die("path allocation");
    snprintf(p,n,"%s%s",prefix,suffix);return p;
}
static mapped route_map(const char *prefix,const char *suffix){
    char *p=route_path(prefix,suffix);int fd=open(p,O_RDONLY);free(p);struct stat st;
    if(fd<0 || fstat(fd,&st) || st.st_size<0)route_die("array open");
    mapped m={.n=(size_t)st.st_size};
    if(m.n){m.p=mmap(NULL,m.n,PROT_READ,MAP_PRIVATE,fd,0);if(m.p==MAP_FAILED)route_die("array map");}
    close(fd);return m;
}
static FILE *route_out(const char *prefix,const char *suffix){
    char *p=route_path(prefix,suffix);FILE *f=fopen(p,"wbx");free(p);if(!f)route_die("output open");return f;
}
static void route_write(FILE *f,const void *p,size_t bytes){if(fwrite(p,1,bytes,f)!=bytes)route_die("write");}
static void save_route(const char *prefix,unsigned fold,int uniform){
    mapped k=route_map(prefix,".keys"),c=route_map(prefix,".totals"),q=route_map(prefix,".selector"),h=route_map(prefix,".coverage");
    size_t n=k.n/8;
    if(k.n%8 || c.n!=n*4 || q.n!=n*12 || h.n!=32)route_die("array sizes");
    const uint32_t *header=h.p;
    if(header[0]!=UINT32_C(0x434e5331) || header[1]!=2 || (header[4]!=1 && header[4]!=2))route_die("coverage header");
    capsule_result result;density_result density;
    observation *obs=calloc(SHADOW_CAP,sizeof(*obs));pair_record *pairs=calloc(PAIR_CAP,sizeof(*pairs));
    uint16_t *edges=calloc(SHADOW_CAP,sizeof(*edges));if(!obs||!pairs||!edges)route_die("workspace");
    int code=make_density_census(k.p,c.p,n?(float*)q.p+2:NULL,n,3,fold,header[4]==1,&result,obs,pairs,edges,&density);
    if(code){fprintf(stderr,"routing status=%d\n",code);exit(2);}
    /* The density and its lower bound already account for sampling. Store
       the actual decision consumed by ani, including insufficient evidence. */
    if(uniform)
        density.candidate_local=result.supported?0:!density.n?-1:density.score_lower>0.01;
    FILE *f=route_out(prefix,".probe");
    uint64_t ph[4]={UINT64_C(0x3150524f42454354),4,result.paired_contexts,20261130};
    route_write(f,ph,32);
    for(size_t i=0;i<result.paired_contexts;i++){route_write(f,&pairs[i].ctx,8);route_write(f,&pairs[i].count,4);}
    if(fclose(f))route_die("probe close");
    f=route_out(prefix,".route.json");
    if(fprintf(f,"{\"fold\":%u,\"contexts\":%zu,\"supported\":%d,\"sampled_children\":%llu,\"edges\":%llu,\"lower\":%.17g,\"candidate_local\":%d,\"pair_probe_contexts\":%llu}\n",
        fold,n,result.supported,(unsigned long long)density.n,(unsigned long long)density.edges,
        density.score_lower,density.candidate_local,(unsigned long long)result.paired_contexts)<0 || fclose(f))route_die("JSON close");
    free(obs);free(pairs);free(edges);
    mapped m[4]={k,c,q,h};for(unsigned i=0;i<4;i++)if(m[i].n)munmap(m[i].p,m[i].n);
}
void collected_route(const char *prefix,unsigned fold){save_route(prefix,fold,0);}
void collected_cache_route(const char *prefix,unsigned fold){save_route(prefix,fold,1);}
