/* The congestion window against the square root laws for periodic and random losses (S09-S10 of
 * docs/theory/05-aimd.md). The constants are computed here independently of src/aimd.c. */
#include "../src/aimd.h"
#include "check.h"
#include "helpers.h"

#include <math.h>

static const uint64_t SEED = 20261227;

/* sqrt(2) / E[Y^(-1/2)] for Y = N_0 + N_1 / 4 + N_2 / 16 + ... with exponential N_k of mean 1, from
 * E[Y^(-1/2)] = 2 / sqrt(pi) times the integral over u > 0 of the product of 1 / (1 + u^2 / 4^k),
 * by the trapezoidal rule in log u. */
static double random_constant(void)
{
    const double h = 0.01;
    double sum = 0;
    for (int i = -4000; i <= 4000; i++) {
        double u = exp(h * i), product = u;
        for (int k = 0; k < 90; k++) {
            product /= 1 + u * u * pow(0.25, k);
        }
        sum += product;
    }
    return sqrt(2) / (2 / sqrt(3.14159265358979323846) * h * sum);
}

/* S09: the constant 1.22 and the sawtooth simulated segment by segment. */
static void test_aimd_periodic(void)
{
    static const double p[4] = {1e-2, 1e-3, 1e-4, 1e-5};
    CHECK(fabs(aimd_periodic(0.25) / 2 - 1.22) <= 0.005); /* Table 1 of Mathis et al. */
    for (int k = 0; k < 4; k++) {
        double w = sqrt(8 / (3 * p[k])); /* the peak: 3 w^2 / 8 = 1 / p segments in w / 2 round trips */
        CHECK_REL(aimd_periodic(p[k]), (1 / p[k]) / (w / 2), 1e-12);
        CHECK_REL(aimd_simulate(p[k], 200, 0), sqrt(1.5 / p[k]), p[k] > 5e-3 ? 0.05 : 0.01);
    }
}

/* S10: the constant 1.31 and 20 replications with random losses. */
static void test_aimd_random(void)
{
    static const struct {
        double p, bound;
        long losses;
    } cases[2] = {{1e-3, 0.015, 5000}, {1e-4, 0.03, 1000}};
    double c = random_constant();
    printf("  constant %.10f\n", c);
    CHECK(fabs(c - 1.31) <= 0.005); /* Table 1 of Mathis et al. */
    CHECK_REL(aimd_random(0.01), 10 * c, 1e-10);
    for (int k = 0; k < 2; k++) {
        double x[R], want = c / sqrt(cases[k].p);
        for (int i = 0; i < R; i++) {
            x[i] = aimd_simulate(cases[k].p, cases[k].losses, SEED + (uint64_t)i);
        }
        printf("  p = %g\n", cases[k].p);
        check_interval("segments per round trip", interval(x, R), want, cases[k].bound * want);
    }
}

static void test_aimd_refuses(void)
{
    CHECK(isnan(aimd_periodic(0)) && isnan(aimd_periodic(1)) && isnan(aimd_random(-1)) &&
          isnan(aimd_random(NAN)));
    CHECK(isnan(aimd_simulate(0, 10, 1)) && isnan(aimd_simulate(1, 10, 1)) &&
          isnan(aimd_simulate(0.01, 0, 1)));
    CHECK(aimd_simulate(0.01, 10, 1) > 0);
}

int main(void)
{
    RUN(test_aimd_periodic);
    RUN(test_aimd_random);
    RUN(test_aimd_refuses);
    CHECK_DONE();
}
