/* An LRU cache against the exact hit rate of small caches and the Che approximation (S05-S06 of
 * docs/theory/03-lru-che.md). The exact hit rate is a sum over all contents of the cache, written
 * out here independently of src/lru.c. */
#include "../src/lru.h"
#include "check.h"
#include "helpers.h"

#include <math.h>

enum { BIG = 10000 };

/* Settings fixed before the model was written. */
static const uint64_t SEED = 20261227;
static const long WARMUP = 100000, REQUESTS = 600000;
static double q[BIG];

/* The probability that the next request is a hit, summed over every ordered content of the cache:
 * item i follows items of total popularity used with probability q_i / (1 - used). */
static double exact(const double *p, int n, int left, unsigned in, double used, double weight)
{
    if (left == 0) {
        return weight * used;
    }
    double sum = 0;
    for (int i = 0; i < n; i++) {
        if (!(in >> i & 1)) {
            sum += exact(p, n, left - 1, in | 1u << i, used + p[i], weight * p[i] / (1 - used));
        }
    }
    return sum;
}

static void simulated(int n, int capacity, Interval *iv, int *ran)
{
    double x[R];
    *ran = 0;
    for (int i = 0; i < R; i++) {
        x[i] = NAN;
        *ran += lru_simulate(q, n, capacity, WARMUP, REQUESTS, SEED + (uint64_t)i, &x[i]) == 0;
    }
    *iv = interval(x, R);
}

static void test_zipf_popularity(void)
{
    double sum = 0, err = 0;
    CHECK(zipf_popularity(BIG, 0.8, q) == 0);
    for (int i = 0; i < BIG; i++) {
        sum += q[i];
        err = worse(err, fabs(q[i] / q[0] * pow(i + 1, 0.8) - 1));
    }
    CHECK_REL(sum, 1.0, 1e-12);
    CHECK_LE(err, 1e-12);
}

/* S05: the simulator against the exact hit rate of six small caches. */
static void test_lru_exact(void)
{
    static const struct {
        int n, capacity;
        double alpha;
    } small[6] = {{2, 1, 1}, {5, 1, 0.8}, {5, 3, 0.8}, {8, 4, 1.2}, {8, 6, 0.5}, {8, 5, 0}};
    for (int k = 0; k < 6; k++) {
        int ran;
        Interval iv;
        CHECK(zipf_popularity(small[k].n, small[k].alpha, q) == 0);
        double want = exact(q, small[k].n, small[k].capacity, 0, 0, 1);
        simulated(small[k].n, small[k].capacity, &iv, &ran);
        printf("  %d of %d items, alpha = %.1f\n", small[k].capacity, small[k].n, small[k].alpha);
        CHECK(ran == R);
        check_interval("hit rate", iv, want, 0.005 * want);
    }
}

/* S06: the characteristic time solves its equation; for equal popularities the hit rate is C / N. */
static void test_che_time(void)
{
    double err = 0, equal = 0;
    static const int capacity[4] = {1, 100, 1000, 9000};
    for (int a = 0; a < 3; a++) {
        CHECK(zipf_popularity(BIG, 0.6 * a, q) == 0);
        for (int k = 0; k < 4; k++) {
            double t = che_time(q, BIG, capacity[k]), sum = 0, hit = 0;
            for (int i = BIG - 1; i >= 0; i--) {
                sum += 1 - exp(-q[i] * t);
                hit += q[i] * (1 - exp(-q[i] * t));
            }
            err = worse(err, fabs(sum / capacity[k] - 1));
            err = worse(err, fabs(che_hit_rate(q, BIG, capacity[k]) / hit - 1));
            if (a == 0) {
                equal = worse(equal, fabs(hit * BIG / capacity[k] - 1));
            }
        }
    }
    CHECK_LE(err, 1e-9);
    CHECK_LE(equal, 1e-9);
}

/* S06: the simulated hit rate within 2 % of the approximation for 10000 items. */
static void test_che_hit_rate(void)
{
    static const double alphas[2] = {0.8, 1.2};
    static const int capacity[4] = {100, 300, 1000, 3000};
    for (int a = 0; a < 2; a++) {
        CHECK(zipf_popularity(BIG, alphas[a], q) == 0);
        for (int k = 0; k < 4; k++) {
            int ran;
            Interval iv;
            simulated(BIG, capacity[k], &iv, &ran);
            printf("  alpha = %.1f, capacity %d: interval +- %.2e\n", alphas[a], capacity[k], iv.half);
            CHECK(ran == R);
            CHECK(iv.half <= 0.005 * iv.mean);
            CHECK_REL(iv.mean, che_hit_rate(q, BIG, capacity[k]), 0.02);
        }
    }
}

static void test_lru_refuses(void)
{
    double p[3] = {0.5, 0.3, 0.2}, hit, zero[3] = {0.5, 0.5, 0};
    CHECK(zipf_popularity(0, 1, p) == -1 && zipf_popularity(3, -1, p) == -1 &&
          zipf_popularity(3, NAN, p) == -1 && zipf_popularity(3, 1, NULL) == -1);
    CHECK(isnan(che_time(p, 3, 0)) && isnan(che_time(p, 3, 3)) && isnan(che_time(zero, 3, 1)) &&
          isnan(che_hit_rate(p, 3, 3)));
    CHECK(lru_simulate(p, 3, 0, 1, 1, 1, &hit) == -1 && lru_simulate(p, 3, 3, 1, 1, 1, &hit) == -1 &&
          lru_simulate(zero, 3, 1, 1, 1, 1, &hit) == -1 && lru_simulate(p, 3, 1, -1, 1, 1, &hit) == -1 &&
          lru_simulate(p, 3, 1, 1, 0, 1, &hit) == -1 && lru_simulate(p, 3, 1, 1, 1, 1, NULL) == -1);
    CHECK(che_time(p, 3, 1) > 0 && lru_simulate(p, 3, 1, 1, 1, 1, &hit) == 0);
}

int main(void)
{
    RUN(test_zipf_popularity);
    RUN(test_lru_exact);
    RUN(test_che_time);
    RUN(test_che_hit_rate);
    RUN(test_lru_refuses);
    CHECK_DONE();
}
