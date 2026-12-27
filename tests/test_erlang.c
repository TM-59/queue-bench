/* The M/M/c queue against the Erlang C formula and the distribution of the wait (S03-S04 of
 * docs/theory/02-mmc-erlang.md). The formula is summed here term by term, independently of
 * src/erlang.c. */
#include "../src/erlang.h"
#include "check.h"
#include "helpers.h"

#include <math.h>

enum { CASES = 4 };

/* Settings fixed in docs/theory/README.md before the model was written. */
static const uint64_t SEED = 20261227;
static const long WARMUP = 50000, CUSTOMERS = 500000;
static const struct {
    int c;
    double rho;
} cases[CASES] = {{1, 0.8}, {2, 0.7}, {5, 0.8}, {10, 0.9}};

/* The formula as it is written: a^c / c! / ((1 - rho) sum_{n < c} a^n / n! + a^c / c!). */
static double erlang_sum(int c, double a)
{
    double term = 1, sum = 0;
    for (int n = 0; n < c; n++) {
        sum += term;
        term *= a / (n + 1);
    }
    return term / ((1 - a / c) * sum + term);
}

/* S03: erlang_c against the sum, the table of Adan and Resing and the single server. */
static void test_erlang_c(void)
{
    static const struct {
        int c;
        double wait, mean; /* Table 5.1 of Adan and Resing: rho = 0.9, mu = 1, two decimals */
    } table[5] = {{1, 0.90, 9.00}, {2, 0.85, 4.26}, {5, 0.76, 1.53}, {10, 0.67, 0.67}, {20, 0.55, 0.28}};
    double err = 0, single = 0;
    int compared = 0;
    for (int c = 1; c <= 100; c++) {
        for (int k = 1; k < 20; k++) {
            double a = c * k / 20.0;
            err = worse(err, fabs(erlang_c(c, a) / erlang_sum(c, a) - 1));
            compared++;
        }
    }
    for (int k = 1; k < 100; k++) {
        single = worse(single, fabs(erlang_c(1, k / 100.0) - k / 100.0));
    }
    printf("  %d pairs of c and load compared\n", compared);
    CHECK(compared == 1900);
    CHECK_LE(err, 1e-12);
    CHECK_LE(single, 1e-15);
    for (int i = 0; i < 5; i++) {
        MMcTheory t = {NAN, NAN, NAN, NAN, NAN, NAN};
        CHECK(mmc_theory(table[i].c, 0.9 * table[i].c, 1, &t) == 0);
        printf("  c = %2d: %.4f %.4f, printed %.2f %.2f\n", table[i].c, t.wait, t.Wq, table[i].wait,
               table[i].mean);
        CHECK(fabs(t.wait - table[i].wait) <= 0.0051);
        CHECK(fabs(t.Wq - table[i].mean) <= 0.0051);
    }
}

/* S03: the averages follow from the probability of waiting and Little's law. */
static void test_mmc_theory(void)
{
    for (int k = 0; k < CASES; k++) {
        int c = cases[k].c;
        double rho = cases[k].rho, mu = 2.5, lambda = rho * c * mu, p = erlang_sum(c, rho * c);
        MMcTheory t = {NAN, NAN, NAN, NAN, NAN, NAN};
        CHECK(mmc_theory(c, lambda, mu, &t) == 0);
        CHECK_REL(t.rho, rho, 1e-12);
        CHECK_REL(t.wait, p, 1e-12);
        CHECK_REL(t.Lq, p * rho / (1 - rho), 1e-12);
        CHECK_REL(t.Wq, p / (c * mu - lambda), 1e-12);
        CHECK_REL(t.L, p * rho / (1 - rho) + c * rho, 1e-12);
        CHECK_REL(t.W, p / (c * mu - lambda) + 1 / mu, 1e-12);
    }
}

/* S03, S04: 20 replications of each case; the fraction that waits, the mean wait and the fraction
 * that waits longer than t = 1 / (c mu - lambda), which is 1 / e of those that wait. */
static void test_mmc_simulation(void)
{
    for (int k = 0; k < CASES; k++) {
        int c = cases[k].c, ran = 0;
        double lambda = cases[k].rho * c, p = erlang_sum(c, lambda), t = 1 / (c - lambda);
        double wait[R], mean[R], late[R];
        for (int i = 0; i < R; i++) {
            MMcRun run = {NAN, NAN, NAN};
            ran += mmc_simulate(c, lambda, 1, WARMUP, CUSTOMERS, t, SEED + (uint64_t)i, &run) == 0;
            wait[i] = run.wait;
            mean[i] = run.Wq;
            late[i] = run.late;
        }
        printf("  c = %d, rho = %.1f: %d of %d replications ran\n", c, cases[k].rho, ran, R);
        CHECK(ran == R);
        check_interval("fraction that waits", interval(wait, R), p, 0.03 * p);
        check_interval("mean wait", interval(mean, R), p * t, 0.08 * p * t);
        check_interval("fraction that waits longer than t", interval(late, R), p * exp(-1),
                       0.08 * p * exp(-1));
    }
}

/* S04: the tail of the wait at three times, and its integral, which is the mean wait. */
static void test_wait_tail(void)
{
    double err = 0;
    for (int k = 0; k < CASES; k++) {
        int c = cases[k].c;
        double lambda = cases[k].rho * c, p = erlang_sum(c, lambda), rate = c - lambda, sum = 0;
        for (int i = 0; i <= 3; i++) {
            double t = i / rate;
            err = worse(err, fabs(mmc_wait_tail(c, lambda, 1, t) / (p * exp(-rate * t)) - 1));
        }
        enum { N = 4000 }; /* Simpson's rule over 40 time constants; step 0.01, error 6e-11 */
        for (int i = 0; i <= N; i++) {
            double w = i == 0 || i == N ? 1 : i % 2 ? 4 : 2;
            sum += w * mmc_wait_tail(c, lambda, 1, 40.0 * i / N / rate);
        }
        sum *= 40.0 / N / rate / 3;
        CHECK_REL(sum, p / rate, 1e-9);
    }
    CHECK_LE(err, 1e-12);
}

static void test_erlang_refuses(void)
{
    MMcTheory t;
    MMcRun r;
    CHECK(isnan(erlang_c(0, 0.5)) && isnan(erlang_c(2, 2)) && isnan(erlang_c(2, 0)) &&
          isnan(erlang_c(2, NAN)));
    CHECK(mmc_theory(2, 2, 1, &t) == -1 && mmc_theory(2, 0, 1, &t) == -1 &&
          mmc_theory(2, 1, 0, &t) == -1 && mmc_theory(0, 1, 1, &t) == -1 &&
          mmc_theory(2, 1, 1, NULL) == -1);
    CHECK(isnan(mmc_wait_tail(2, 1, 1, -1)) && isnan(mmc_wait_tail(2, 3, 1, 1)));
    CHECK(mmc_simulate(2, 3, 1, 10, 10, 1, 1, &r) == -1 && mmc_simulate(2, 1, 1, -1, 10, 1, 1, &r) == -1 &&
          mmc_simulate(2, 1, 1, 10, 0, 1, 1, &r) == -1 && mmc_simulate(2, 1, 1, 10, 10, -1, 1, &r) == -1 &&
          mmc_simulate(2, 1, 1, 10, 10, 1, 1, NULL) == -1);
    CHECK(mmc_theory(2, 1, 1, &t) == 0 && mmc_simulate(2, 1, 1, 10, 10, 1, 1, &r) == 0);
}

int main(void)
{
    RUN(test_erlang_c);
    RUN(test_mmc_theory);
    RUN(test_mmc_simulation);
    RUN(test_wait_tail);
    RUN(test_erlang_refuses);
    CHECK_DONE();
}
