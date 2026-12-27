/* Hit rates of an LRU cache: a stub until the checks of tests/test_lru.c are in place. */
#include "lru.h"

#include <math.h>

int zipf_popularity(int n, double alpha, double *q)
{
    (void)n;
    (void)alpha;
    (void)q;
    return -1;
}

double che_time(const double *q, int n, int capacity)
{
    (void)q;
    (void)n;
    (void)capacity;
    return NAN;
}

double che_hit_rate(const double *q, int n, int capacity)
{
    (void)q;
    (void)n;
    (void)capacity;
    return NAN;
}

int lru_simulate(const double *q, int n, int capacity, long warmup, long requests, uint64_t seed,
                 double *hit)
{
    (void)q;
    (void)n;
    (void)capacity;
    (void)warmup;
    (void)requests;
    (void)seed;
    (void)hit;
    return -1;
}
