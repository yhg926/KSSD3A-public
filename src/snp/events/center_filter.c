#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void fail(const char *message) {
    fprintf(stderr, "%s\n", message);
    exit(2);
}

/* Forbidding one diagonal edge tests whether every optimal path needs it. */
static unsigned edit(const unsigned char *a, const unsigned char *b, int forbid) {
    unsigned char prev[64], row[64];
    for (unsigned j = 0; j <= 63; ++j) prev[j] = j;
    for (unsigned i = 1; i <= 63; ++i) {
        row[0] = i;
        for (unsigned j = 1; j <= 63; ++j) {
            unsigned v = prev[j] + 1, t = row[j-1] + 1;
            if (t < v) v = t;
            if (!(forbid && i == 32 && j == 32)) {
                t = prev[j-1] + (a[i-1] != b[j-1]);
                if (t < v) v = t;
            }
            row[j] = v;
        }
        memcpy(prev, row, sizeof(prev));
    }
    return prev[63];
}

static uint64_t word(const char *s) {
    if (strlen(s) != 16) fail("expected 16-digit hexadecimal word");
    for (unsigned i = 0; i < 16; ++i)
        if (!((s[i] >= '0' && s[i] <= '9') || (s[i] >= 'a' && s[i] <= 'f')))
            fail("invalid hexadecimal word");
    errno = 0; char *end;
    uint64_t v = strtoull(s, &end, 16);
    if (errno || *end) fail("word overflow");
    return v;
}

static void decode(uint64_t first, uint64_t second, unsigned char *s) {
    if (second >> 62) fail("31-base word exceeds width");
    for (unsigned i = 0; i < 32; ++i) s[i] = (first >> (2*(31-i))) & 3;
    for (unsigned i = 0; i < 31; ++i) s[32+i] = (second >> (2*(30-i))) & 3;
}

int main(int argc, char **argv) {
    if (argc != 3) {
        fputs("usage: center_filter input.events.tsv output.tsv\n", stderr);
        return 64;
    }
    FILE *input = fopen(argv[1], "r");
    if (!input) fail("cannot open input");
    char *line = NULL; size_t cap = 0; ssize_t n = getline(&line, &cap, input);
    if (n < 0 || strcmp(line, "A0\tA1\tB0\tB1\tobservations\texample_context\texample_offset\n"))
        fail("unsupported event header");
    FILE *output = fopen(argv[2], "wx");
    if (!output) fail("cannot create output; overwrite forbidden");
    if (fputs("event\tA0\tA1\tB0\tB1\tH\tE\tE_without\tmandatory_center\n", output) == EOF)
        fail("header write");
    size_t count = 0, kept = 0;
    while ((n = getline(&line, &cap, input)) >= 0) {
        if (n > 512 || n == 0 || line[n-1] != '\n') fail("invalid event line size");
        line[n-1] = 0;
        char *save = NULL, *fields[8]; unsigned nf = 0;
        for (char *p = strtok_r(line, "\t", &save); p; p = strtok_r(NULL, "\t", &save)) {
            if (nf == 8) fail("too many fields");
            fields[nf++] = p;
        }
        if (nf != 7 || count >= 1000000) fail("invalid field count or event capacity");
        uint64_t v[4];
        for (unsigned i = 0; i < 4; ++i) v[i] = word(fields[i]);
        unsigned char a[63], b[63];
        decode(v[0], v[1], a); decode(v[2], v[3], b);
        if (a[31] == b[31]) fail("event lacks center mismatch");
        unsigned h = 0;
        for (unsigned i = 0; i < 63; ++i) h += a[i] != b[i];
        unsigned e = edit(a, b, 0), without = edit(a, b, 1), keep = without > e;
        if (e > h || without < e) fail("edit invariant");
        if (fprintf(output, "%zu\t%016"PRIx64"\t%016"PRIx64"\t%016"PRIx64
                    "\t%016"PRIx64"\t%u\t%u\t%u\t%u\n",
                    count, v[0], v[1], v[2], v[3], h, e, without, keep) < 0)
            fail("event write");
        ++count; kept += keep;
    }
    if (ferror(input) || fclose(input) || fclose(output)) fail("I/O completion");
    free(line);
    printf("{\"events\":%zu,\"kept\":%zu,\"removed\":%zu}\n", count, kept, count-kept);
    return 0;
}
