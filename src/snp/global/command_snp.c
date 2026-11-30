#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>
#include <limits.h>
#include <errno.h>
#include <err.h>
#include <math.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <omp.h>
#include <zlib.h>
#include "global_basic.h"
#include "command_snp.h"
#include "sketch_consensus.h"
#include "../../../klib/kseq.h"
#if defined(__x86_64__)
#include <immintrin.h>
#endif

KSEQ_INIT(gzFile, gzread)

typedef struct { void *p; size_t bytes; } snp_map_t;
typedef struct {
    uint64_t key, observed;
    uint32_t expected, alleles;
    uint16_t positions, good;
} snp_target_t;
typedef struct {
    char *name, *dir, **reads;
    size_t nreads, nkeys, nrequests, request_cap, ntargets, hash_size;
    uint64_t *requests;
    snp_map_t keys, abundance, consensus;
    dim_sketch_stat_t stat;
    snp_target_t *targets;
    uint32_t *hash;
} snp_sample_t;
typedef struct { size_t a, b; uint64_t shared, different, sections, multi, dstar, mstar, ustar; } snp_pair_t;
enum snp_evidence { SNP_READS, SNP_SKETCH, SNP_NONE };
typedef struct { uint32_t counts[10][4], multi[10]; uint16_t bad; } snp_counts_t;
typedef struct { uint64_t start; uint32_t target, object; unsigned forward; } snp_hit_t;

static void *snp_alloc(size_t n, size_t size)
{
    if (size && n > SIZE_MAX / size) errx(2, "SNP allocation overflow");
    void *p = calloc(n ? n : 1, size);
    if (!p) err(2, "SNP allocation");
    return p;
}

static void *snp_grow(void *p, size_t n, size_t size)
{
    if (size && n > SIZE_MAX / size) errx(2, "SNP allocation overflow");
    void *q = realloc(p, n * size);
    if (!q) err(2, "SNP allocation");
    return q;
}

static char *snp_path(const char *dir, const char *file)
{
    size_t n = strlen(dir) + strlen(file) + 2;
    char *p = snp_alloc(n, 1);
    snprintf(p, n, "%s/%s", dir, file);
    return p;
}

static snp_map_t snp_map(const char *dir, const char *name)
{
    char *path = snp_path(dir, name);
    int fd = open(path, O_RDONLY);
    if (fd < 0) err(2, "%s", path);
    struct stat st;
    if (fstat(fd, &st) || st.st_size < 0 || !S_ISREG(st.st_mode)) errx(2, "invalid file %s", path);
    snp_map_t m = {NULL, (size_t)st.st_size};
    if ((off_t)m.bytes != st.st_size) errx(2, "file too large: %s", path);
    if (m.bytes) {
        m.p = mmap(NULL, m.bytes, PROT_READ, MAP_PRIVATE, fd, 0);
        if (m.p == MAP_FAILED) err(2, "mmap %s", path);
    }
    close(fd); free(path);
    return m;
}

static void snp_unmap(snp_map_t m) { if (m.bytes) munmap(m.p, m.bytes); }

static int snp_u64_cmp(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static int snp_hit_cmp(const void *a, const void *b)
{
    const snp_hit_t *x = a, *y = b;
    return (x->target > y->target) - (x->target < y->target);
}

static uint64_t snp_hash(uint64_t x)
{
    x ^= x >> 30; x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27; x *= UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static size_t snp_lookup(const snp_sample_t *s, uint64_t ctx)
{
    size_t k = snp_hash(ctx) & (s->hash_size - 1);
    while (s->hash[k]) {
        size_t i = s->hash[k] - 1;
        if ((s->targets[i].key >> 20) == ctx) return i;
        k = (k + 1) & (s->hash_size - 1);
    }
    return SIZE_MAX;
}

static uint16_t snp_positions(uint64_t xor_keys)
{
    uint16_t bits = 0;
    for (int p = 0; p < 10; ++p)
        if ((xor_keys >> (2 * (9 - p))) & 3) bits |= 1u << p;
    return bits;
}

static void snp_request(snp_sample_t *s, size_t index, uint16_t positions)
{
    if (s->nrequests == s->request_cap) {
        s->request_cap = s->request_cap ? s->request_cap * 2 : 1024;
        s->requests = snp_grow(s->requests, s->request_cap, sizeof(uint64_t));
    }
    s->requests[s->nrequests++] = ((uint64_t)index << 10) | positions;
}

static void snp_candidates(snp_sample_t *a, snp_sample_t *b, snp_pair_t *pair,
                           enum snp_evidence evidence)
{
    const uint64_t *ak = a->keys.p, *bk = b->keys.p;
    size_t i = 0, j = 0;
    while (i < a->nkeys && j < b->nkeys) {
        uint64_t ac = ak[i] >> 20, bc = bk[j] >> 20;
        if (ac < bc) { ++i; continue; }
        if (bc < ac) { ++j; continue; }
        ++pair->shared;
        uint16_t positions = snp_positions(ak[i] ^ bk[j]);
        if (positions) {
            unsigned n = __builtin_popcount(positions);
            ++pair->different; pair->sections += n; pair->multi += n > 1;
            if (evidence == SNP_READS) {
                snp_request(a, i, positions); snp_request(b, j, positions);
            } else {
                uint16_t good = positions;
                if (evidence == SNP_SKETCH) {
                    uint32_t aw = ((uint32_t *)a->consensus.p)[i];
                    uint32_t bw = ((uint32_t *)b->consensus.p)[j];
                    good &= (aw >> 20) & (bw >> 20) & snp_positions((aw ^ bw) & 0xfffff);
                }
                unsigned accepted = __builtin_popcount(good);
                pair->dstar += accepted > 0;
                pair->mstar += accepted; pair->ustar += accepted > 1;
            }
        }
        ++i; ++j;
    }
}

static void snp_make_targets(snp_sample_t *s)
{
    if (s->nrequests) qsort(s->requests, s->nrequests, sizeof(uint64_t), snp_u64_cmp);
    size_t n = 0;
    for (size_t i = 0; i < s->nrequests; ++i) {
        if (n && (s->requests[n-1] >> 10) == (s->requests[i] >> 10))
            s->requests[n-1] |= s->requests[i] & 1023;
        else s->requests[n++] = s->requests[i];
    }
    if (n >= UINT32_MAX) errx(2, "too many SNP candidate contexts");
    s->ntargets = n; s->targets = snp_alloc(n, sizeof(snp_target_t));
    s->hash_size = 2;
    while (s->hash_size < n * 2) s->hash_size *= 2;
    s->hash = snp_alloc(s->hash_size, sizeof(uint32_t));
    for (size_t i = 0; i < n; ++i) {
        size_t idx = s->requests[i] >> 10;
        s->targets[i].key = ((uint64_t *)s->keys.p)[idx];
        s->targets[i].expected = ((uint32_t *)s->abundance.p)[idx];
        s->targets[i].positions = s->requests[i] & 1023;
        size_t slot = snp_hash(s->targets[i].key >> 20) & (s->hash_size - 1);
        while (s->hash[slot]) slot = (slot + 1) & (s->hash_size - 1);
        s->hash[slot] = (uint32_t)i + 1;
    }
    free(s->requests); s->requests = NULL;
}

static void snp_inc(uint32_t *v)
{
    if (*v == UINT32_MAX) errx(2, "SNP evidence count overflow");
    ++*v;
}

/* Read-local reduction preserves physical-position deduplication without storing reads. */
static void snp_reduce_read(snp_sample_t *s, snp_counts_t *counts,
                            snp_hit_t *hits, size_t n, uint64_t **locations, size_t *capacity)
{
    if (n > 1) qsort(hits, n, sizeof(*hits), snp_hit_cmp);
    for (size_t begin = 0, end; begin < n; begin = end) {
        end = begin + 1;
        while (end < n && hits[end].target == hits[begin].target) ++end;
        snp_target_t *target = &s->targets[hits[begin].target];
        snp_counts_t *stat = &counts[hits[begin].target];
        if (*capacity < end - begin) {
            *capacity = end - begin;
            *locations = snp_grow(*locations, *capacity, sizeof(uint64_t));
        }
        for (int p = 0; p < 10; ++p) {
            if (!(target->positions & (1u << p))) continue;
            size_t used = 0; unsigned allele = 0;
            for (size_t k = begin; k < end; ++k) {
                unsigned offset = hits[k].forward ? 2 + 3*p : 29 - 3*p;
                uint64_t location = hits[k].start + offset;
                (*locations)[k-begin] = (location << 2) | ((hits[k].object >> (2*(9-p))) & 3);
            }
            size_t m = end - begin;
            if (m > 1) qsort(*locations, m, sizeof(uint64_t), snp_u64_cmp);
            for (size_t i = 0, j; i < m; i = j) {
                j = i + 1;
                while (j < m && ((*locations)[j] >> 2) == ((*locations)[i] >> 2)) ++j;
                if ((*locations)[i] != (*locations)[j-1]) stat->bad |= 1u << p;
                else { ++used; allele = (*locations)[i] & 3; }
            }
            if (used == 1) snp_inc(&stat->counts[p][allele]);
            else if (used > 1) snp_inc(&stat->multi[p]);
        }
    }
}

static uint64_t snp_pack_portable(uint64_t x, uint64_t mask)
{
    (void)mask;
    uint64_t ctx = 0, obj = 0;
    for (int i = 0; i < 10; ++i) {
        ctx |= (x & 15) << (4*i); x >>= 4;
        obj |= (x & 3) << (2*i); x >>= 2;
    }
    return (((x & 15) << 40 | ctx) << 20) | obj;
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("bmi2")))
static uint64_t snp_pack_bmi2(uint64_t x, uint64_t mask)
{
    return (_pext_u64(x, mask) << 20) | _pext_u64(x, ~mask);
}
#endif

static void snp_verify(snp_sample_t *s, uint64_t (*pack)(uint64_t, uint64_t))
{
    if (!s->ntargets) return;
    snp_counts_t *counts = snp_alloc(s->ntargets, sizeof(snp_counts_t));
    uint8_t *filter = snp_alloc(1u << 20, 1);
    for (size_t i = 0; i < s->ntargets; ++i) filter[(s->targets[i].key >> 20) & ((1u<<20)-1)] = 1;
    uint64_t mask = UINT64_MAX;
    for (int p = 2; p < 32; p += 3) mask &= ~(UINT64_C(3) << (2*(31-p)));
    snp_hit_t *hits = NULL; size_t hitcap = 0, loccap = 0;
    uint64_t *locations = NULL, records = 0;
    int8_t bases[256]; memset(bases, -1, sizeof bases);
    bases['A'] = bases['a'] = 0; bases['C'] = bases['c'] = 1;
    bases['G'] = bases['g'] = 2; bases['T'] = bases['t'] = 3;
    for (size_t file = 0; file < s->nreads; ++file) {
        gzFile in = gzopen(s->reads[file], "rb");
        if (!in) err(2, "%s", s->reads[file]);
        gzbuffer(in, 1u << 20);
        kseq_t *seq = kseq_init(in);
        if (!seq) errx(2, "SNP reader allocation failed");
        int status;
        while ((status = kseq_read(seq)) >= 0) {
            if (seq->seq.l > (UINT64_MAX >> 2) - 32) errx(2, "read too long");
            uint64_t fwd = 0, rev = 0; unsigned valid = 0; size_t nhits = 0;
            ++records;
            for (size_t p = 0; p < seq->seq.l; ++p) {
                int b = bases[(unsigned char)seq->seq.s[p]];
                if (b < 0) { valid = 0; fwd = rev = 0; continue; }
                fwd = (fwd << 2) | (unsigned)b;
                rev = (rev >> 2) | ((uint64_t)(b ^ 3) << 62);
                if (valid < 32 && ++valid < 32) continue;
                unsigned forward = (fwd & mask) < (rev & mask);
                uint64_t key = pack(forward ? fwd : rev, mask), ctx = key >> 20;
                if (!filter[ctx & ((1u<<20)-1)]) continue;
                size_t target = snp_lookup(s, ctx);
                if (target == SIZE_MAX) continue;
                if (key == s->targets[target].key) ++s->targets[target].observed;
                if (nhits == hitcap) {
                    hitcap = hitcap ? hitcap * 2 : 64;
                    hits = snp_grow(hits, hitcap, sizeof(*hits));
                }
                hits[nhits++] = (snp_hit_t){p-31, (uint32_t)target, key & ((1u<<20)-1), forward};
            }
            snp_reduce_read(s, counts, hits, nhits, &locations, &loccap);
        }
        int zerror; gzerror(in, &zerror);
        if (status != -1 || (zerror != Z_OK && zerror != Z_STREAM_END))
            errx(2, "invalid or truncated read file: %s", s->reads[file]);
        kseq_destroy(seq);
        if (gzclose(in) != Z_OK) errx(2, "error closing read file");
    }
    for (size_t i = 0; i < s->ntargets; ++i) {
        snp_target_t *t = &s->targets[i];
        if (t->observed != t->expected)
            errx(2, "raw/sketch abundance mismatch: %s key=%" PRIu64 " observed=%" PRIu64 " expected=%u",
                 s->name, t->key, t->observed, t->expected);
        for (int p = 0; p < 10; ++p) {
            uint64_t total = 0, max = 0; unsigned mode = 0;
            for (unsigned b = 0; b < 4; ++b) {
                total += counts[i].counts[p][b];
                if (counts[i].counts[p][b] > max) { max = counts[i].counts[p][b]; mode = b; }
            }
            t->alleles |= mode << (2*(9-p));
            if (!(counts[i].bad & (1u << p)) && total >= 4 && max*10 >= total*9 && counts[i].multi[p] < 2)
                t->good |= 1u << p;
        }
    }
    fprintf(stderr, "SNP verified %s: records=%" PRIu64 " candidate_contexts=%zu\n", s->name, records, s->ntargets);
    free(filter); free(counts); free(hits); free(locations);
}

static void snp_load_sketch(snp_sample_t *s)
{
    snp_map_t m = snp_map(s->dir, "lcofiles.stat");
    if (m.bytes < sizeof(s->stat)) errx(2, "invalid sketch stat: %s", s->dir);
    memcpy(&s->stat, m.p, sizeof(s->stat)); snp_unmap(m);
    if (s->stat.infile_num != 1 || s->stat.conflict || !s->stat.koc ||
        s->stat.coden_len != 11 || s->stat.klen != 32 || s->stat.hclen || s->stat.holen ||
        s->stat.drfold < 0 || s->stat.drfold > 31)
        errx(64, "SNP mode needs one default-pattern, conflict-free, abundance-retaining read sketch per sample");
    m = snp_map(s->dir, "lcofiles.qc");
    if (m.bytes != sizeof(dim_sketch_qc_stat_t) || !(((dim_sketch_qc_stat_t *)m.p)->flags & DIM_SKETCH_QC_ORDERED))
        errx(64, "SNP mode requires --readsQC-ordered sketches");
    snp_unmap(m);
    s->keys = snp_map(s->dir, "comblco");
    s->abundance = snp_map(s->dir, "comblco.a");
    if (s->keys.bytes % 8 || s->abundance.bytes != s->keys.bytes/2) errx(2, "invalid SNP sketch payload");
    s->nkeys = s->keys.bytes/8;
    if (s->nkeys > (UINT64_MAX >> 10)) errx(2, "sketch too large");
    m = snp_map(s->dir, "comblco.index");
    if (m.bytes != 16 || ((uint64_t *)m.p)[0] || ((uint64_t *)m.p)[1] != s->nkeys)
        errx(2, "invalid SNP sketch index");
    snp_unmap(m);
    uint64_t *keys = s->keys.p;
    for (size_t i = 1; i < s->nkeys; ++i)
        if ((keys[i] >> 20) <= (keys[i-1] >> 20)) errx(2, "non-unique or unordered SNP sketch contexts");
}

static size_t snp_find_sample(snp_sample_t *s, size_t n, const char *name)
{
    for (size_t i = 0; i < n; ++i) if (!strcmp(s[i].name, name)) return i;
    errx(64, "unknown sample: %s", name);
}

static void snp_help(void)
{
    puts("Experimental native SNP estimator\n"
         "kssd3a ani --estimate-snps --snp-inputs samples.tsv [-p THREADS] -o result.tsv\n"
         "Optional: --snp-pairs pairs.tsv (otherwise all nonself pairs)\n"
         "Optional: --snp-evidence reads|sketch|none (default reads).\n"
         "Sketch evidence requires --sketch-consensus; sketch/none take two-column\n"
         "sample ID, sketch directory manifests and never open raw reads.\n"
         "Input TSV has no header: sample ID, ordered-QC sketch directory, raw read path(s).\n"
         "Pair TSV has no header: sample ID, sample ID. No truth values.\n"
         "Sketch each sample with sketch -T -f N -a -A --readsQC-ordered first.\n"
         "Both inputs require the same fold/pattern; fold is read from metadata.\n"
         "Existing output paths are refused. Ordinary ANI modes are unchanged.");
}

int run_snp_estimator(int argc, char **argv)
{
    const char *inputs = NULL, *pairs_path = NULL, *output = NULL; int threads = 1;
    enum snp_evidence evidence = SNP_READS;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--estimate-snps")) continue;
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) { snp_help(); return 0; }
        const char *key = argv[i];
        if (i+1 >= argc) errx(64, "missing SNP option value for %s", key);
        const char *value = argv[++i];
        if (!strcmp(key, "--snp-inputs")) inputs = value;
        else if (!strcmp(key, "--snp-evidence")) {
            if (!strcmp(value, "reads")) evidence = SNP_READS;
            else if (!strcmp(value, "sketch")) evidence = SNP_SKETCH;
            else if (!strcmp(value, "none")) evidence = SNP_NONE;
            else errx(64, "--snp-evidence requires reads, sketch, or none");
        }
        else if (!strcmp(key, "--snp-pairs")) pairs_path = value;
        else if (!strcmp(key, "-o")) output = value;
        else if (!strcmp(key, "-p")) {
            char *end; long v = strtol(value, &end, 10);
            if (!*value || *end || v < 1 || v > 256) errx(64, "invalid SNP thread count");
            threads = (int)v;
        } else errx(64, "unsupported SNP option %s", key);
    }
    if (!inputs || !output) errx(64, "SNP mode requires --snp-inputs and -o");
    struct stat outstat;
    if (!lstat(output, &outstat)) errx(64, "output already exists: %s", output);
    if (errno != ENOENT) err(2, "%s", output);
    FILE *f = fopen(inputs, "r"); if (!f) err(2, "%s", inputs);
    char *line = NULL; size_t cap = 0, ns = 0; snp_sample_t *samples = NULL;
    while (getline(&line, &cap, f) >= 0) {
        line[strcspn(line, "\r\n")] = 0;
        if (!*line || *line == '#') continue;
        if (*line == '\t' || strstr(line, "\t\t") || line[strlen(line)-1] == '\t')
            errx(64, "sample manifest contains an empty field");
        samples = snp_grow(samples, ns+1, sizeof(*samples));
        snp_sample_t *s = &samples[ns]; memset(s, 0, sizeof(*s));
        char *next, *cell = strtok_r(line, "\t", &next);
        if (!cell) errx(64, "missing sample ID");
        s->name = strdup(cell);
        for (size_t i = 0; i < ns; ++i)
            if (!strcmp(samples[i].name, s->name)) errx(64, "duplicate sample ID");
        cell = strtok_r(NULL, "\t", &next);
        if (!cell) errx(64, "missing sketch directory for %s", s->name);
        s->dir = strdup(cell);
        while ((cell = strtok_r(NULL, "\t", &next))) {
            if (evidence != SNP_READS) errx(64, "sketch/none evidence requires exactly two manifest columns");
            if (access(cell, R_OK)) err(2, "raw reads %s", cell);
            s->reads = snp_grow(s->reads, s->nreads+1, sizeof(char *));
            s->reads[s->nreads++] = strdup(cell);
        }
        if (!s->nreads && evidence == SNP_READS) errx(64, "missing raw reads for %s", s->name);
        snp_load_sketch(s);
        if (evidence == SNP_SKETCH) {
            snp_map_t header = snp_map(s->dir, CONSENSUS_META);
            const uint32_t expected[4] = {CONSENSUS_MAGIC, 1, 4, 90};
            if (header.bytes != sizeof(expected) || memcmp(header.p, expected, sizeof(expected)))
                errx(2, "invalid consensus metadata: %s", s->dir);
            snp_unmap(header);
            s->consensus = snp_map(s->dir, CONSENSUS_FILE);
            if (s->consensus.bytes != s->nkeys*sizeof(uint32_t))
                errx(2, "consensus length does not match sketch: %s", s->dir);
            for (size_t i = 0; i < s->nkeys; ++i)
                if (((uint32_t *)s->consensus.p)[i] >> 30)
                    errx(2, "invalid consensus reserved bits");
        }
        if (ns && (s->stat.hash_id != samples[0].stat.hash_id || s->stat.drfold != samples[0].stat.drfold))
            errx(64, "incompatible SNP sketch fold/pattern");
        ++ns;
    }
    if (ferror(f)) err(2, "reading sample manifest");
    fclose(f);
    if (ns < 2) errx(64, "SNP mode requires at least two samples");
    snp_pair_t *pairs = NULL; size_t np = 0;
    if (pairs_path) {
        f = fopen(pairs_path, "r"); if (!f) err(2, "%s", pairs_path);
        while (getline(&line, &cap, f) >= 0) {
            line[strcspn(line, "\r\n")] = 0;
            if (!*line || *line == '#') continue;
            char *next, *a = strtok_r(line, "\t", &next), *b = strtok_r(NULL, "\t", &next);
            if (!a || !b || strtok_r(NULL, "\t", &next)) errx(64, "pair TSV needs exactly two sample IDs");
            size_t ai = snp_find_sample(samples, ns, a), bi = snp_find_sample(samples, ns, b);
            if (ai == bi) errx(64, "self pair is not a SNP comparison");
            if (ai > bi) { size_t tmp = ai; ai = bi; bi = tmp; }
            for (size_t j = 0; j < np; ++j)
                if (pairs[j].a == ai && pairs[j].b == bi) errx(64, "duplicate pair");
            pairs = snp_grow(pairs, np+1, sizeof(*pairs)); pairs[np++] = (snp_pair_t){.a=ai,.b=bi};
        }
        if (ferror(f)) err(2, "reading pair manifest");
        fclose(f);
    } else {
        if (ns > SIZE_MAX/(ns-1)) errx(2, "too many sample pairs");
        np = ns*(ns-1)/2; pairs = snp_alloc(np, sizeof(*pairs)); size_t p = 0;
        for (size_t i = 0; i < ns; ++i) for (size_t j = i+1; j < ns; ++j)
            pairs[p++] = (snp_pair_t){.a=i,.b=j};
    }
    if (!np) errx(64, "no SNP pairs selected");
    free(line);
    double start = omp_get_wtime();
    for (size_t p = 0; p < np; ++p)
        snp_candidates(&samples[pairs[p].a], &samples[pairs[p].b], &pairs[p], evidence);
    if (evidence == SNP_READS)
        for (size_t i = 0; i < ns; ++i) snp_make_targets(&samples[i]);
    fprintf(stderr, "SNP candidate extraction: %.6f s\n", omp_get_wtime()-start);
    uint64_t (*pack)(uint64_t, uint64_t) = snp_pack_portable;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("bmi2")) pack = snp_pack_bmi2;
#endif
    start = omp_get_wtime();
    if (evidence == SNP_READS) {
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t i = 0; i < ns; ++i) snp_verify(&samples[i], pack);
        fprintf(stderr, "SNP read verification: %.6f s\n", omp_get_wtime()-start);
    } else fprintf(stderr, "SNP evidence: %s; no raw-read scan\n", evidence == SNP_SKETCH ? "sketch consensus" : "none");
    f = fopen(output, "wx"); if (!f) err(2, "%s", output);
    fprintf(f, "sample_a\tsample_b\tfold\tA\tB\tC\tD\tM\tU\tD_star\tM_star\tU_star\tcorrection\testimated_snps\tstatus\n");
    for (size_t p = 0; p < np; ++p) {
        snp_pair_t *pair = &pairs[p]; snp_sample_t *a = &samples[pair->a], *b = &samples[pair->b];
        uint64_t d = pair->dstar, m = pair->mstar, u = pair->ustar;
        for (size_t i = 0; i < a->ntargets; ++i) {
            snp_target_t *at = &a->targets[i]; size_t j = snp_lookup(b, at->key >> 20);
            if (j == SIZE_MAX) continue;
            snp_target_t *bt = &b->targets[j];
            uint16_t good = at->good & bt->good & snp_positions(at->key ^ bt->key) & snp_positions(at->alleles ^ bt->alleles);
            unsigned n = __builtin_popcount(good); d += n>0; m += n; u += n>1;
        }
        fprintf(f, "%s\t%s\t%d\t%zu\t%zu\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64,
                a->name,b->name,a->stat.drfold,a->nkeys,b->nkeys,pair->shared,pair->different,pair->sections,pair->multi,d,m,u);
        if (!pair->shared) fputs("\tNA\tNA\tno_shared_context\n", f);
        else {
            double correction = (double)a->nkeys * (double)b->nkeys / ((double)pair->shared * (double)pair->shared);
            double estimate = ldexp((double)d, a->stat.drfold) / 10.0 * correction;
            fprintf(f, "\t%.17g\t%.17g\testimate\n", correction, estimate);
        }
    }
    if (ferror(f) || fclose(f)) errx(2, "failed writing SNP output");
    for (size_t i = 0; i < ns; ++i) {
        snp_sample_t *s = &samples[i];
        snp_unmap(s->keys); snp_unmap(s->abundance); snp_unmap(s->consensus);
        free(s->name); free(s->dir); free(s->targets); free(s->hash);
        for (size_t j = 0; j < s->nreads; ++j) free(s->reads[j]);
        free(s->reads);
    }
    free(samples); free(pairs);
    return 0;
}
