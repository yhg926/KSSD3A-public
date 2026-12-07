#include "query_common.h"
int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: phase_query A.phase.gz B.phase.gz events.tsv output.tsv\n"); return 64; }
    uint32_t endian = 1; if (*(uint8_t *)&endian != 1) ph_die("little endian required");
    FILE *input = fopen(argv[3], "r"); if (!input) ph_die("events input open");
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
    uint64_t fold = scan(argv[1], events, targets, 2*count, 0);
    if (scan(argv[2], events, targets, 2*count, 1) != fold) ph_die("mixed primary folds");
    FILE *out = fopen(argv[4], "wx"); if (!out) ph_die("output open (refusing overwrite)");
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
