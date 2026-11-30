#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int nr_pipeline_main(int argc, char **argv);
int nr_reduce_main(int argc, char **argv);

static char *output_path(const char *dir, const char *name) {
    size_t n = strlen(dir) + strlen(name) + 2;
    char *p = malloc(n);
    if (!p) {
        fputs("local_compare: allocation failed\n", stderr);
        exit(2);
    }
    snprintf(p, n, "%s/%s", dir, name);
    return p;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fputs("usage: local_compare new_output_dir pairs.u32x2 prefixA prefixB [prefix...]\n", stderr);
        return 64;
    }
    int result = nr_pipeline_main(argc, argv);
    if (result) return result;

    char *counts = output_path(argv[1], "final.tsv");
    char *events = output_path(argv[1], "anchors.tsv");
    char **args = calloc((size_t)argc + 3, sizeof(*args));
    if (!args) {
        fputs("local_compare: allocation failed\n", stderr);
        free(counts);
        free(events);
        return 2;
    }
    args[0] = argv[0];
    args[1] = argv[1];
    args[2] = argv[2];
    args[3] = counts;
    args[4] = events;
    for (int i = 3; i < argc; ++i) args[i + 2] = argv[i];
    result = nr_reduce_main(argc + 2, args);
    free(args);
    free(counts);
    free(events);
    return result;
}
