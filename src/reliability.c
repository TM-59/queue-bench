/* System reliability: a stub until the checks of tests/test_reliability.c are in place. */
#include "reliability.h"

#include <math.h>

double reliability_series(const double *p, int n)
{
    (void)p;
    (void)n;
    return NAN;
}

double reliability_parallel(const double *p, int n)
{
    (void)p;
    (void)n;
    return NAN;
}

double reliability_k_of_n(const double *p, int n, int k)
{
    (void)p;
    (void)n;
    (void)k;
    return NAN;
}

double reliability_simulate(const double *p, int n, int k, long trials, uint64_t seed)
{
    (void)p;
    (void)n;
    (void)k;
    (void)trials;
    (void)seed;
    return NAN;
}
