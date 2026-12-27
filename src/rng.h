/* The pseudo-random numbers of the simulations: xoshiro256** (Blackman and Vigna), its state filled
 * by splitmix64 from a 64-bit seed. */
#ifndef RNG_H
#define RNG_H

#include <stdint.h>

typedef struct {
    uint64_t s[4];
} Rng;

/* Fill the state from seed. */
void rng_seed(Rng *r, uint64_t seed);

/* A uniform number (k + 0.5) / 2^53 in (0, 1), from the top 53 bits k of the next output. */
double rng_uniform(Rng *r);

/* An exponential time with the given rate, -log(u) / rate. */
double rng_exponential(Rng *r, double rate);

#endif
