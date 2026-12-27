/* Reliability of systems of independent components (docs/theory/06-reliability.md). Component i works
 * with probability p[i]. */
#ifndef RELIABILITY_H
#define RELIABILITY_H

#include <stdint.h>

/* The probability that all of n components work. NaN unless n >= 1 and every p is in [0, 1]. */
double reliability_series(const double *p, int n);

/* The probability that at least one of n components works, with the same conditions. */
double reliability_parallel(const double *p, int n);

/* The probability that at least k of n components work. NaN unless also 1 <= k <= n, or when memory
 * runs out. */
double reliability_k_of_n(const double *p, int n, int k);

/* The fraction of trials in which at least k of n components work, with the state of every component
 * drawn at random. NaN for the same bad input or trials < 1. */
double reliability_simulate(const double *p, int n, int k, long trials, uint64_t seed);

#endif
