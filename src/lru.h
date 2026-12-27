/* Hit rates of an LRU cache: the Che approximation and a simulation (docs/theory/03-lru-che.md). */
#ifndef LRU_H
#define LRU_H

#include <stdint.h>

/* Fill q[0..n-1] with the Zipf popularity q_i proportional to 1 / (i + 1)^alpha, summing to 1.
 * Returns 0, or -1 when n < 1, alpha is negative or not finite, or q is NULL. */
int zipf_popularity(int n, double alpha, double *q);

/* The characteristic time of a cache of capacity items: the root t of
 * sum (1 - exp(-q_i t)) = capacity. NaN unless 0 < capacity < n and every q_i > 0. */
double che_time(const double *q, int n, int capacity);

/* The hit rate of the Che approximation, sum q_i (1 - exp(-q_i t)) at t = che_time. NaN for input
 * che_time refuses. */
double che_hit_rate(const double *q, int n, int capacity);

/* Simulate an LRU cache under independent requests with popularity q (summing to 1): discard the
 * first warmup requests, then store the fraction of hits among the next requests in hit. Returns 0,
 * or -1 unless 0 < capacity < n, every q_i > 0, warmup >= 0, requests >= 1 and hit is not NULL, or
 * when memory runs out. */
int lru_simulate(const double *q, int n, int capacity, long warmup, long requests, uint64_t seed,
                 double *hit);

#endif
