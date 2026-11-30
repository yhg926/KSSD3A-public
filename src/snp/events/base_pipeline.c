#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <sys/stat.h>
#include <unistd.h>
#include "../compare/local_select.c"
#include "../compare/pair_count.c"

int local_search_main(int, char **);
int endpoint_search_main(int, char **);
typedef struct {
    uint32_t parent;
    uint8_t distance, flip, ungapped, reserved, clips[4];
    uint32_t candidate_checks;
    uint64_t qgram_passes, align_calls;
} endpoint;
_Static_assert(sizeof(endpoint) == 32, "endpoint layout");
typedef struct {
    size_t n;
    uint64_t *keys;
    uint32_t *totals, *support;
    float *selector;
    uint8_t *coverage, *keep, *needed, *eligible;
    uint32_t header[8];
    const char *prefix;
} sample;
typedef struct { unsigned a, b; } pair;
static const double fits[8] = {
    .8953185954206081, .7177494504413967, 25.95975340475891, .007223748934523788,
    5.735797817681379, .0024787521766663585, 100.00000000000004, .010138165899356408
};
static const double coeff[4] = {-8.433323162905898, 1.1079941048313082, -.2769905326094762, -6.};
static void die(const char *s) { fprintf(stderr, "pipeline: %s\n", s); exit(2); }
static void *alloc(size_t n, size_t unit) {
    if (unit && n > SIZE_MAX/unit) die("size overflow");
    void *p = calloc(n ? n : 1, unit); if (!p) die("allocation"); return p;
}
static char *path(const char *prefix, const char *suffix) {
    size_t n = strlen(prefix)+strlen(suffix)+1; char *s = alloc(n, 1);
    snprintf(s, n, "%s%s", prefix, suffix); return s;
}
static void *read_array(const char *prefix, const char *suffix, size_t unit, size_t *n) {
    char *name = path(prefix, suffix); struct stat st;
    if (stat(name, &st) || st.st_size < 0 || (uintmax_t)st.st_size > SIZE_MAX || (size_t)st.st_size%unit)
        die("invalid array size");
    *n = (size_t)st.st_size/unit; void *p = alloc(*n, unit); FILE *f = fopen(name, "rb");
    if (!f || fread(p, unit, *n, f) != *n || fclose(f)) die("array read");
    free(name); return p;
}
static void write_array(const char *prefix, const char *suffix, const void *a, size_t n, size_t unit) {
    char *name = path(prefix, suffix); FILE *f = fopen(name, "wbx");
    if (!f || (n && fwrite(a, unit, n, f) != n) || fclose(f)) die("array write (refusing overwrite)");
    free(name);
}
static uint64_t rc(uint64_t x, unsigned n) {
    uint64_t y = 0; for (unsigned i = 0; i < n; ++i) { y = (y << 2) | ((x&3)^3); x >>= 2; } return y;
}
static sample load(const char *prefix) {
    sample s = {.prefix=prefix}; size_t n;
    s.keys = read_array(prefix, ".keys", 8, &s.n);
    if (s.n >= UINT32_MAX/2) die("context count exceeds endpoint index limit");
    s.totals = read_array(prefix, ".totals", 4, &n); if (n != s.n) die("totals size");
    s.support = read_array(prefix, ".support", 40, &n); if (n != s.n) die("support size");
    s.selector = read_array(prefix, ".selector", 12, &n); if (n != s.n) die("selector size");
    uint32_t *h = read_array(prefix, ".coverage", 4, &n); if (n != 8) die("header size");
    memcpy(s.header, h, 32); free(h);
    if (s.header[0] != UINT32_C(0x434e5331) || s.header[1] != 2 || s.header[2] != 4 || s.header[3] != 90 ||
        (s.header[4] != 1 && s.header[4] != 2)) die("unsupported coverage header");
    s.coverage = alloc(s.n, 1); s.keep = alloc(s.n, 1);
    s.needed = alloc(s.n, 1); s.eligible = alloc(s.n, 1);
    qc_neighbor *nb = alloc(s.n, sizeof(*nb)); uint8_t *local = alloc(s.n, 1);
    for (size_t i = 0; i < s.n; ++i) {
        uint64_t ctx = s.keys[i] >> 20;
        if (s.totals[i] < 4 || ctx > rc(ctx,22) || (i && ctx <= (s.keys[i-1] >> 20))) die("context order/canonical/count");
        s.eligible[i] = 1;
        for (unsigned p = 0; p < 10; ++p) {
            uint32_t support = s.support[i*10+p];
            if (support > s.totals[i]) die("support exceeds total");
            if (UINT64_C(10)*support < UINT64_C(9)*s.totals[i]) s.eligible[i] = 0;
        }
        for (unsigned j = 0; j < 3; ++j)
            if (!isfinite(s.selector[3*i+j]) || s.selector[3*i+j] < 0 || s.selector[3*i+j] > 1)
                die("selector not finite probability");
        nb[i].parent = UINT32_MAX;
    }
    size_t bad;
    if (qc_local_select(s.n, s.totals, s.selector, 3, 0, 1, 2, nb, fits,
        s.header[6], s.header[7], s.header[4] == 1, local, s.coverage, s.keep, &bad)) die("coverage selection");
    free(local); free(nb); return s;
}
static void proposals(sample *s, const pair *pairs, size_t np, unsigned ns) {
    for (unsigned a = 0; a < ns; ++a) memset(s[a].needed, 0, s[a].n);
    for (size_t k = 0; k < np; ++k) {
        sample *a = s+pairs[k].a, *b = s+pairs[k].b;
        size_t i = 0, j = 0;
        while (i < a->n && j < b->n) {
            uint64_t ac = a->keys[i] >> 20, bc = b->keys[j] >> 20;
            if (ac < bc) { ++i; continue; } if (bc < ac) { ++j; continue; }
            if (a->keep[i] && b->keep[j]) {
                uint64_t diff = a->keys[i]^b->keys[j];
                for (unsigned p = 0; p < 10; ++p) if ((diff & (UINT64_C(3) << (2*p))) &&
                    UINT64_C(10)*a->support[i*10+p] >= UINT64_C(9)*a->totals[i] &&
                    UINT64_C(10)*b->support[j*10+p] >= UINT64_C(9)*b->totals[j]) {
                    a->needed[i] = b->needed[j] = 1; break;
                }
            }
            ++i; ++j;
        }
    }
}
static void screen(sample *s, const char *out, unsigned stage) {
    size_t nq = 0; for (size_t i = 0; i < s->n; ++i) nq += s->needed[i];
    uint32_t *ids = alloc(nq, 4); size_t j = 0;
    for (size_t i = 0; i < s->n; ++i) if (s->needed[i]) ids[j++] = (uint32_t)i;
    char *qfile = path(out, ".queries"), *ofile = path(out, ".neighbors");
    char *kfile = path(s->prefix, ".keys"), *tfile = path(s->prefix, ".totals");
    write_array(out, ".queries", ids, nq, 4);
    if (nq && !stage) {
        char *argv[] = {"local_search", kfile, tfile, qfile, ofile, NULL};
        if (local_search_main(5, argv)) die("local search failed");
        size_t n; qc_neighbor *sparse = read_array(out, ".neighbors", sizeof(*sparse), &n);
        if (n != nq) die("local search result size");
        qc_neighbor *full = alloc(s->n, sizeof(*full));
        for (size_t i = 0; i < s->n; ++i) full[i].parent = UINT32_MAX;
        for (size_t i = 0; i < nq; ++i) full[ids[i]] = sparse[i];
        uint8_t *local = alloc(s->n, 1); size_t bad;
        if (qc_local_select(s->n, s->totals, s->selector, 3, 0, 1, 2, full, fits,
            s->header[6], s->header[7], s->header[4] == 1, local, s->coverage, s->keep, &bad)) die("local score");
        free(local); free(full); free(sparse);
    } else if (nq) {
        char *efile = path(out, ".eligible"); write_array(out, ".eligible", s->eligible, s->n, 1);
        char *argv[] = {"endpoint_search", kfile, tfile, qfile, efile, ofile, NULL};
        if (endpoint_search_main(6, argv)) die("endpoint search failed");
        size_t n; endpoint *neighbors = read_array(out, ".neighbors", sizeof(*neighbors), &n);
        if (n != nq) die("endpoint result size");
        for (size_t i = 0; i < nq; ++i) if (neighbors[i].parent != UINT32_MAX) {
            uint32_t p = neighbors[i].parent, child = ids[i];
            if (p >= s->n || !s->eligible[p] || s->totals[p] <= s->totals[child]) die("endpoint parent");
            double q = s->selector[3*(size_t)p+2], tail; uint8_t eligible = 1, keep, fallback; size_t bad;
            if (qc_nb_score(1, s->totals+child, s->totals+p, &q, &neighbors[i].distance, &eligible,
                coeff, .001, &tail, &keep, &fallback, &bad)) die("endpoint score");
            s->keep[child] &= keep;
        }
        free(efile); free(neighbors);
    } else write_array(out, ".neighbors", ids, 0, 1);
    write_array(out, ".keep", s->keep, s->n, 1);
    fprintf(stderr, "{\"stage\":%u,\"prefix\":\"%s\",\"contexts\":%zu,\"queries\":%zu}\n", stage, s->prefix, s->n, nq);
    free(ids); free(qfile); free(ofile); free(kfile); free(tfile);
}
int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr,"usage: pipeline fold new_output_dir pairs.u32x2 prefixA prefixB [prefix...]\n"); return 64; }
    char *end; long f = strtol(argv[1], &end, 10);
    if (!*argv[1] || *end || f < 0 || f > 24) return 64;
    uint16_t endian = 1; if (*(uint8_t*)&endian != 1) die("little endian required");
    unsigned ns = (unsigned)argc-4; size_t np; pair *pairs = read_array(argv[3], "", sizeof(pair), &np);
    for (size_t i = 0; i < np; ++i) if (pairs[i].a >= ns || pairs[i].b >= ns) die("pair index");
    if (mkdir(argv[2], 0700)) die("output directory must be new");
    sample *s = alloc(ns, sizeof(*s)); for (unsigned i = 0; i < ns; ++i) s[i] = load(argv[i+4]);
    for (unsigned stage = 0; stage < 2; ++stage) {
        proposals(s, pairs, np, ns);
        for (unsigned i = 0; i < ns; ++i) {
            char suffix[64]; snprintf(suffix, sizeof suffix, "/sample_%u_stage_%u", i, stage);
            char *out = path(argv[2], suffix); screen(s+i, out, stage); free(out);
        }
    }
    char *name = path(argv[2], "/predictions.tsv"); FILE *out = fopen(name,"wx"); if (!out) die("output open");
    fputs("a\tb\tfold\tD\tprediction\n", out);
    for (size_t k = 0; k < np; ++k) {
        sample *a=s+pairs[k].a, *b=s+pairs[k].b; uint64_t counts[4]; double estimate;
        if (qc_pair_count(a->n,a->keys,a->totals,a->support,a->keep,
            b->n,b->keys,b->totals,b->support,b->keep,(unsigned)f,counts,&estimate)) die("pair count");
        fprintf(out,"%u\t%u\t%ld\t%llu\t%.17g\n",pairs[k].a,pairs[k].b,f,(unsigned long long)counts[3],estimate);
    }
    if (fclose(out)) die("output close");
    free(name);
    for (unsigned i=0;i<ns;++i) {
        free(s[i].keys); free(s[i].totals); free(s[i].support); free(s[i].selector);
        free(s[i].coverage); free(s[i].keep); free(s[i].needed); free(s[i].eligible);
    }
    free(s); free(pairs); return 0;
}
