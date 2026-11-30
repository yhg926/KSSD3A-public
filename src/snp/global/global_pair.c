/* Invoke the retained native candidate/consensus comparison, not a new formula. */
#include "command_snp.c"
static void load_global(snp_sample_t *s,const char *prefix){
    char path[4096];
    const char *suffix[2]={".global.keys",".global.consensus"};
    snp_map_t *m[2]={&s->keys,&s->consensus};
    for(unsigned i=0;i<2;i++){
        if(snprintf(path,sizeof path,"%s%s",prefix,suffix[i])>=(int)sizeof path)errx(2,"path too long");
        FILE *f=fopen(path,"rb");if(!f)err(2,"input open");
        if(fseek(f,0,SEEK_END))err(2,"seek");long bytes=ftell(f);if(bytes<0)err(2,"size");rewind(f);
        m[i]->bytes=(size_t)bytes;m[i]->p=snp_alloc(bytes,1);
        if(fread(m[i]->p,1,bytes,f)!=(size_t)bytes || fclose(f))errx(2,"array read");
    }
    if(s->keys.bytes%8 || s->consensus.bytes!=s->keys.bytes/2)errx(2,"array sizes");
    s->nkeys=s->keys.bytes/8;uint64_t *k=s->keys.p;
    for(size_t i=1;i<s->nkeys;i++)if((k[i]>>20)<=(k[i-1]>>20))errx(2,"unsorted contexts");
}
int main(int argc,char **argv){
    if(argc!=4){fprintf(stderr,"usage: global_pair fold A_prefix B_prefix\n");return 64;}
    char *end;long f=strtol(argv[1],&end,10);if(end==argv[1]||*end||(f!=0&&f!=4))return 64;
    snp_sample_t a={0},b={0};load_global(&a,argv[2]);load_global(&b,argv[3]);
    snp_pair_t p={0};snp_candidates(&a,&b,&p,SNP_SKETCH);
    double estimate=p.shared?ldexp((double)p.dstar,(int)f)/10.*(double)a.nkeys*b.nkeys/((double)p.shared*p.shared):NAN;
    printf("A\tB\tC\tD\tM\tU\tDstar\tMstar\tUstar\testimate\n%zu\t%zu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%.17g\n",
        a.nkeys,b.nkeys,(unsigned long long)p.shared,(unsigned long long)p.different,
        (unsigned long long)p.sections,(unsigned long long)p.multi,(unsigned long long)p.dstar,
        (unsigned long long)p.mstar,(unsigned long long)p.ustar,estimate);
    free(a.keys.p);free(a.consensus.p);free(b.keys.p);free(b.consensus.p);return 0;
}
