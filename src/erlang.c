/* The M/M/c queue: a stub until the checks of tests/test_erlang.c are in place. */
#include "erlang.h"

#include <math.h>

double erlang_c(int c, double a)
{
    (void)c;
    (void)a;
    return NAN;
}

int mmc_theory(int c, double lambda, double mu, MMcTheory *out)
{
    (void)c;
    (void)lambda;
    (void)mu;
    (void)out;
    return -1;
}

double mmc_wait_tail(int c, double lambda, double mu, double t)
{
    (void)c;
    (void)lambda;
    (void)mu;
    (void)t;
    return NAN;
}

int mmc_simulate(int c, double lambda, double mu, long warmup, long customers, double t,
                 uint64_t seed, MMcRun *out)
{
    (void)c;
    (void)lambda;
    (void)mu;
    (void)warmup;
    (void)customers;
    (void)t;
    (void)seed;
    (void)out;
    return -1;
}
