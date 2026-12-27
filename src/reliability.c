/* System reliability: products, the k-of-n recurrence and a simulation. */
#include "reliability.h"
#include "rng.h"

#include <math.h>
#include <stdlib.h>

static int good_components(const double *p, int n)
{
    if (!p || n < 1) {
        return 0;
    }
    for (int i = 0; i < n; i++) {
        if (!(p[i] >= 0) || !(p[i] <= 1)) {
            return 0;
        }
    }
    return 1;
}

double reliability_series(const double *p, int n)
{
    if (!good_components(p, n)) {
        return NAN;
    }
    double all = 1;
    for (int i = 0; i < n; i++) {
        all *= p[i];
    }
    return all;
}

double reliability_parallel(const double *p, int n)
{
    if (!good_components(p, n)) {
        return NAN;
    }
    double none = 1;
    for (int i = 0; i < n; i++) {
        none *= 1 - p[i];
    }
    return 1 - none;
}

double reliability_k_of_n(const double *p, int n, int k)
{
    if (!good_components(p, n) || k < 1 || k > n) {
        return NAN;
    }
    double *q = calloc((size_t)n + 1, sizeof *q); /* q[m]: exactly m of the components so far work */
    if (!q) {
        return NAN;
    }
    q[0] = 1;
    for (int j = 0; j < n; j++) {
        for (int m = j + 1; m > 0; m--) {
            q[m] = p[j] * q[m - 1] + (1 - p[j]) * q[m];
        }
        q[0] *= 1 - p[j];
    }
    double sum = 0;
    for (int m = k; m <= n; m++) {
        sum += q[m];
    }
    free(q);
    return sum;
}

double reliability_simulate(const double *p, int n, int k, long trials, uint64_t seed)
{
    if (!good_components(p, n) || k < 1 || k > n || trials < 1) {
        return NAN;
    }
    Rng rng;
    rng_seed(&rng, seed);
    long working = 0;
    for (long t = 0; t < trials; t++) {
        int up = 0;
        for (int i = 0; i < n; i++) {
            up += rng_uniform(&rng) < p[i];
        }
        working += up >= k;
    }
    return (double)working / (double)trials;
}
