/*
 * Cosine similarity between a reference protein and a set of proteins, using
 * spaced 4-mers over the Murphy 10-letter alphabet (wildcard at position 2 or 3).
 *
 * Build:
 *   gcc -O3 -std=c11 -shared -fPIC kmerize_seqs.c -o libkmerize_seqs.so -lm -pthread
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <threads.h>

#define K 4
#define UNDEFINED 255
#define DIM 2000 /* 1000 (a_cd) + 1000 (ab_d) */

typedef struct {
    int start, end;
    const unsigned char *map;
    const uint32_t *ref;
    double ref_norm;
    const char *const *seqs;
    double *sims;
} ThreadArgs;

static void build_murphy_map(unsigned char map[256]) {
    static const char *groups[10] = {"LVIM", "C", "A", "G", "ST",
                                     "P", "FYW", "EDNQ", "KR", "H"};
    memset(map, UNDEFINED, 256);
    for (int g = 0; g < 10; g++) {
        for (const char *q = groups[g]; *q; q++) {
            map[(unsigned char)*q] = (unsigned char)g;
            map[(unsigned char)(*q + 32)] = (unsigned char)g; /* lower case */
        }
    }
}

/* Fills counts (size DIM). K-mers containing X, B, Z, U, O, * are skipped. */
static void vectorize(const char *seq, const unsigned char map[256],
                      uint32_t counts[DIM]) {
    memset(counts, 0, DIM * sizeof *counts);
    size_t len = strlen(seq);

    for (size_t l = 0; l + K <= len; l++) { /* includes the last k-mer */
        unsigned a = map[(unsigned char)seq[l]];
        unsigned b = map[(unsigned char)seq[l + 1]];
        unsigned c = map[(unsigned char)seq[l + 2]];
        unsigned d = map[(unsigned char)seq[l + 3]];
        if (a == UNDEFINED || b == UNDEFINED || c == UNDEFINED || d == UNDEFINED)
            continue;

        counts[100 * a + 10 * c + d]++;        /* a_cd */
        counts[1000 + 100 * a + 10 * b + d]++; /* ab_d */
    }
}

static double norm_of(const uint32_t v[DIM]) {
    uint64_t sum = 0;
    for (int i = 0; i < DIM; i++)
        sum += (uint64_t)v[i] * v[i];
    return sqrt((double)sum);
}

static double cosine(const uint32_t a[DIM], double norm_a,
                     const uint32_t b[DIM], double norm_b) {
    if (norm_a == 0.0 || norm_b == 0.0)
        return 0.0;
    uint64_t dot = 0;
    for (int i = 0; i < DIM; i++)
        dot += (uint64_t)a[i] * b[i];
    double sim = (double)dot / (norm_a * norm_b);
    return sim > 1.0 ? 1.0 : sim;
}

static int kmer_worker(void *arg) {
    ThreadArgs *t = arg;
    uint32_t counts[DIM]; /* 8 KB, reused for every sequence */

    for (int i = t->start; i < t->end; i++) {
        vectorize(t->seqs[i], t->map, counts);
        t->sims[i] = cosine(counts, norm_of(counts), t->ref, t->ref_norm);
    }
    return 0;
}

void free_doubles(double *arr) {
    free(arr);
}

/* Returns n_strs similarities (release with free_doubles), or NULL on failure. */
double *kmer_seqs(const char *reference, const char *const *seqs,
                  int n_strs, int n_threads) {
    if (n_strs <= 0)
        return NULL;
    if (n_threads < 1)
        n_threads = 1;
    if (n_threads > n_strs)
        n_threads = n_strs;

    unsigned char map[256];
    uint32_t ref[DIM];
    build_murphy_map(map);
    vectorize(reference, map, ref);
    double ref_norm = norm_of(ref);

    double *sims = calloc((size_t)n_strs, sizeof *sims);
    thrd_t *threads = calloc((size_t)n_threads, sizeof *threads);
    ThreadArgs *args = calloc((size_t)n_threads, sizeof *args);
    int *started = calloc((size_t)n_threads, sizeof *started);
    if (!sims || !threads || !args || !started) {
        free(sims);
        sims = NULL;
        goto done;
    }

    int chunk = n_strs / n_threads, remainder = n_strs % n_threads, offset = 0;
    for (int t = 0; t < n_threads; t++) {
        int size = chunk + (t < remainder ? 1 : 0);
        args[t] = (ThreadArgs){offset, offset + size, map, ref, ref_norm, seqs, sims};
        offset += size;

        if (n_threads > 1 &&
            thrd_create(&threads[t], kmer_worker, &args[t]) == thrd_success)
            started[t] = 1;
        else
            kmer_worker(&args[t]); /* run in this thread */
    }
    for (int t = 0; t < n_threads; t++)
        if (started[t])
            thrd_join(threads[t], NULL);

done:
    free(threads);
    free(args);
    free(started);
    return sims;
}
