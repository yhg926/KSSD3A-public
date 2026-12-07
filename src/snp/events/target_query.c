#include "query_common.h"
#include "../../../klib/kseq.h"
KSEQ_INIT(gzFile,gzread)
typedef struct {uint64_t key;uint32_t value,used;} wanted;
static void from_reads(char **paths,int n,event *events,target *targets,size_t nt,unsigned sample){
    if(!nt)return;
    size_t slots=16;while(slots<nt*2)slots*=2;
    wanted *h=calloc(slots,sizeof(*h));if(!h)ph_die("target allocation");
    for(size_t i=0;i<nt;i++){
        uint64_t k=targets[i].hash;size_t j=k&(slots-1);
        while(h[j].used&&h[j].key!=k)j=(j+1)&(slots-1);
        h[j].key=k;h[j].used=1;
    }
    unsigned char lut[256];memset(lut,4,sizeof lut);
    for(unsigned i=0;i<4;i++)lut[(unsigned)"ACGT"[i]]=lut[(unsigned)"acgt"[i]]=i;
    for(int a=0;a<n;a++){
        gzFile f=gzopen(paths[a],"rb");if(!f)ph_die("target reads open");gzbuffer(f,4u<<20);
        kseq_t *s=kseq_init(f);if(!s)ph_die("target reader allocation");int status;
        while((status=kseq_read(s))>=0){
            if(s->qual.l!=s->seq.l)ph_die("target FASTQ quality required");
            ph_word fw=0,rv=0;unsigned valid=0;
            for(size_t i=0;i<s->seq.l;i++){
                unsigned b=lut[(unsigned char)s->seq.s[i]],q=(unsigned char)s->qual.s[i]-33u;
                if(q>93)ph_die("target invalid Phred+33");
                if(b>3||q<20){valid=0;fw=rv=0;continue;}
                fw=((fw<<2)|b)&(((ph_word)1<<126)-1);rv=(rv>>2)|((ph_word)(b^3)<<124);
                if(valid<63&&++valid<63)continue;
                uint64_t k=ph_hash(fw<rv?fw:rv);size_t j=k&(slots-1);
                while(h[j].used && h[j].key!=k)j=(j+1)&(slots-1);
                if(h[j].used){if(h[j].value==UINT32_MAX)ph_die("target count overflow");++h[j].value;}
            }
        }
        int e;gzerror(f,&e);if(status!=-1||(e!=Z_OK&&e!=Z_STREAM_END))ph_die("target FASTQ truncated");
        kseq_destroy(s);if(gzclose(f)!=Z_OK)ph_die("target close");
    }
    for(size_t i=0;i<nt;i++){
        uint64_t k=targets[i].hash;size_t j=k&(slots-1);
        while(h[j].key!=k||!h[j].used)j=(j+1)&(slots-1);
        events[targets[i].event_id].counts[sample][targets[i].allele]=h[j].value;
    }
    free(h);
}

int main(int argc, char **argv) {
    if(argc<7)return 64;
    int typed=strcmp(argv[4],"--types")==0;
    if(typed && argc<9)return 64;
    int na=atoi(argv[typed?5:4]),nb=typed?atoi(argv[6]):argc-5-na;
    int first=typed?7:5;
    uint64_t fold=strtoul(argv[3],NULL,10);
    if(na<0||nb<0||na>2||nb>2||(!typed&&(!na||!nb))||
       argc!=first+(na?na:1)+(nb?nb:1)||(fold!=0&&fold!=4))return 64;
    uint32_t endian = 1; if (*(uint8_t *)&endian != 1) ph_die("little endian required");
    FILE *input = fopen(argv[1], "r"); if (!input) ph_die("events input open");
    char *line = NULL; size_t capacity = 0, count = 0, reserved = 0; event *events = NULL;
    if (getline(&line, &capacity, input) < 0 || strncmp(line, "A0\tA1\tB0\tB1\t", 12)) ph_die("event header");
    while (getline(&line, &capacity, input) >= 0) {
        if (strlen(line) > 4096 || count >= (1u << 20)) ph_die("event limit");
        if (count == reserved) {
            reserved = reserved ? reserved * 2 : 64;
            void *p = realloc(events, reserved * sizeof(*events)); if (!p) ph_die("event allocation"); events = p;
        }
        event *value = &events[count]; memset(value, 0, sizeof(*value));
        char *cursor = line;
        for (unsigned j = 0; j < 4; ++j) {
            char *token = strsep(&cursor, "\t"), *end;
            if (!token || !*token || strlen(token) > 16 || token[0] == '-') ph_die("event hexadecimal word");
            errno = 0; value->words[j] = strtoull(token, &end, 16);
            if (errno || *end) ph_die("event hexadecimal word");
        }
        if (!cursor || value->words[1] >> 62 || value->words[3] >> 62) ph_die("event word encoding");
        ph_word a = ((ph_word)value->words[0] << 62) | value->words[1];
        ph_word b = ((ph_word)value->words[2] << 62) | value->words[3];
        if (a == b) ph_die("identical event words");
        ph_word delta = a ^ b;
        for (unsigned j = 0; j < 63; ++j) { value->differences += !!(delta & 3); delta >>= 2; }
        value->hashes[0] = ph_canonical_hash(a); value->hashes[1] = ph_canonical_hash(b);
        value->ambiguous = value->hashes[0] == value->hashes[1]; ++count;
    }
    if (ferror(input) || fclose(input)) ph_die("events read");
    free(line);
    target *targets = count ? malloc(2 * count * sizeof(*targets)) : NULL;
    if (count && !targets) ph_die("target allocation");
    for (size_t i = 0; i < count; ++i) for (unsigned j = 0; j < 2; ++j)
        targets[2*i+j] = (target){events[i].hashes[j], i, j};
    if (count) qsort(targets, 2*count, sizeof(*targets), target_order);
    char **wa=argv+first,**wb=wa+(na?na:1);
    if(na)from_reads(wa,na,events,targets,2*count,0);
    else if(scan(wa[0],events,targets,2*count,0)!=fold)ph_die("saved fold mismatch");
    if(nb)from_reads(wb,nb,events,targets,2*count,1);
    else if(scan(wb[0],events,targets,2*count,1)!=fold)ph_die("saved fold mismatch");
    FILE *out = fopen(argv[2], "wx"); if (!out) ph_die("output open (refusing overwrite)");
    fprintf(out, "event\tsignature\tdifferences\tA_word1\tA_word2\tB_word1\tB_word2\tA_bound\tB_bound\tthreshold\tstatus\tflag\n");
    double threshold = count ? .01/(2*count) : 0.; size_t rejected = 0;
    for (size_t i = 0; i < count; ++i) {
        event *value = &events[i]; double bound[2] = {1.,1.}; unsigned flag = 0;
        double ratio = pow(.01/(3*.99), value->differences), probability = ratio/(1+ratio);
        for (unsigned sample = 0; sample < 2; ++sample) if (!value->ambiguous && value->counts[sample][0] && value->counts[sample][1]) {
            bound[sample] = fmin(1., ((double)value->counts[sample][0] + value->counts[sample][1])*probability + 8e-9);
            if (bound[sample] <= threshold) flag = 1;
        }
        rejected += flag;
        fprintf(out, "%zu\t%016llx:%016llx:%016llx:%016llx\t%u\t%llu\t%llu\t%llu\t%llu\t%.17g\t%.17g\t%.17g\t%s\t%u\n",
                i, (unsigned long long)value->words[0], (unsigned long long)value->words[1],
                (unsigned long long)value->words[2], (unsigned long long)value->words[3], value->differences,
                (unsigned long long)value->counts[0][0], (unsigned long long)value->counts[0][1],
                (unsigned long long)value->counts[1][0], (unsigned long long)value->counts[1][1],
                bound[0],bound[1],threshold,value->ambiguous ? "ambiguous_word_pair" : "tested",flag);
    }
    if (fclose(out)) ph_die("output close");
    fprintf(stderr, "{\"fold\":%llu,\"candidates\":%zu,\"rejected\":%zu,\"retained\":%zu}\n",
            (unsigned long long)fold,count,rejected,count-rejected);
    free(targets); free(events); return 0;
}
