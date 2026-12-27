/* System reliability against the sum over all 2^n states, simulation and mean lifetimes (S11-S12 of
 * docs/theory/06-reliability.md). */
#include "../src/reliability.h"
#include "../src/rng.h"
#include "check.h"
#include "helpers.h"

#include <math.h>

enum { MAXN = 10 };

/* The probability that at least k components work, summed over all states of the system. */
static double enumerate(const double *p, int n, int k)
{
    double total = 0;
    for (unsigned state = 0; state < 1u << n; state++) {
        double weight = 1;
        int up = 0;
        for (int i = 0; i < n; i++) {
            int works = state >> i & 1;
            weight *= works ? p[i] : 1 - p[i];
            up += works;
        }
        total += up >= k ? weight : 0;
    }
    return total;
}

/* S11: series and parallel systems of 1 to 10 random components. */
static void test_series_parallel(void)
{
    Rng rng;
    double p[MAXN], series = 0, parallel = 0;
    rng_seed(&rng, 20261227);
    for (int r = 0; r < 200; r++) {
        int n = 1 + r % MAXN;
        for (int i = 0; i < n; i++) {
            p[i] = rng_uniform(&rng);
        }
        series = worse(series, fabs(reliability_series(p, n) - enumerate(p, n, n)));
        parallel = worse(parallel, fabs(reliability_parallel(p, n) - enumerate(p, n, 1)));
    }
    CHECK_LE(series, 1e-12);
    CHECK_LE(parallel, 1e-12);
}

/* S12: k of n for every k, and the three cases it contains. */
static void test_k_of_n(void)
{
    Rng rng;
    double p[MAXN], err = 0, ends = 0;
    rng_seed(&rng, 20261228);
    for (int r = 0; r < 200; r++) {
        int n = 1 + r % MAXN;
        for (int i = 0; i < n; i++) {
            p[i] = rng_uniform(&rng);
        }
        for (int k = 1; k <= n; k++) {
            err = worse(err, fabs(reliability_k_of_n(p, n, k) - enumerate(p, n, k)));
        }
        ends = worse(ends, fabs(reliability_k_of_n(p, n, n) - reliability_series(p, n)));
        ends = worse(ends, fabs(reliability_k_of_n(p, n, 1) - reliability_parallel(p, n)));
    }
    CHECK_LE(err, 1e-12);
    CHECK_LE(ends, 1e-12);
    static const double same[3] = {0.9, 0.9, 0.9}; /* 2 of 3: 3 q^2 - 2 q^3 */
    CHECK_REL(reliability_k_of_n(same, 3, 2), 3 * 0.81 - 2 * 0.729, 1e-14);
}

/* S11, S12: the simulated fraction lies inside the 99.9 % interval of a binomial fraction. */
static void test_reliability_monte_carlo(void)
{
    enum { TRIALS = 1000000 };
    static const double p[8] = {0.95, 0.9, 0.8, 0.7, 0.85, 0.6, 0.75, 0.5};
    static const struct {
        int n, k;
    } cases[8] = {{2, 2}, {4, 4}, {8, 8}, {2, 1}, {4, 1}, {3, 2}, {5, 3}, {8, 5}};
    for (int c = 0; c < 8; c++) {
        int n = cases[c].n, k = cases[c].k;
        double want = enumerate(p, n, k), half = 3.291 * sqrt(want * (1 - want) / TRIALS);
        double got = reliability_simulate(p, n, k, TRIALS, (uint64_t)(100 + c));
        printf("  %d of %d: %.6f +- %.6f vs %.6f\n", k, n, got, half, want);
        CHECK(fabs(got - want) <= half);
        CHECK_LE(half, 0.002);
    }
}

/* S12: components with exponential lifetimes of mean 1. The mean lifetime of the system, the integral
 * of its reliability, is 1 / k + ... + 1 / n. */
static void test_mean_lifetime(void)
{
    enum { STEPS = 40000 };
    static const struct {
        int n, k;
    } cases[4] = {{5, 5}, {5, 1}, {3, 2}, {10, 4}};
    for (int c = 0; c < 4; c++) {
        double h = 40.0 / STEPS, sum = 0, want = 0, p[MAXN];
        for (int j = cases[c].k; j <= cases[c].n; j++) {
            want += 1.0 / j;
        }
        for (int s = 0; s <= STEPS; s++) { /* Simpson's rule on [0, 40] */
            for (int i = 0; i < cases[c].n; i++) {
                p[i] = exp(-h * s);
            }
            sum += (s == 0 || s == STEPS ? 1 : s % 2 ? 4 : 2) * reliability_k_of_n(p, cases[c].n, cases[c].k);
        }
        CHECK_REL(sum * h / 3, want, 1e-9);
    }
}

static void test_reliability_refuses(void)
{
    static const double good[2] = {0.5, 1}, bad[2] = {0.5, 1.5}, none[2] = {NAN, 0.5};
    CHECK(isnan(reliability_series(good, 0)) && isnan(reliability_series(NULL, 2)) &&
          isnan(reliability_series(bad, 2)) && isnan(reliability_parallel(none, 2)));
    CHECK(isnan(reliability_k_of_n(good, 2, 0)) && isnan(reliability_k_of_n(good, 2, 3)) &&
          isnan(reliability_k_of_n(bad, 2, 1)));
    CHECK(isnan(reliability_simulate(good, 2, 1, 0, 1)) && isnan(reliability_simulate(good, 2, 3, 10, 1)));
    CHECK(reliability_series(good, 2) == 0.5 && reliability_parallel(good, 2) == 1);
}

int main(void)
{
    RUN(test_series_parallel);
    RUN(test_k_of_n);
    RUN(test_reliability_monte_carlo);
    RUN(test_mean_lifetime);
    RUN(test_reliability_refuses);
    CHECK_DONE();
}
