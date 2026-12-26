/* The M/M/1 queue: its closed forms and an event-by-event simulation (docs/theory/01-mm1-little.md). */
#ifndef QUEUE_H
#define QUEUE_H

#include <stdint.h>

/* Steady-state averages of an M/M/1 queue. */
typedef struct {
    double rho; /* load lambda / mu */
    double L;   /* mean number in system */
    double Lq;  /* mean number waiting */
    double W;   /* mean time in system */
    double Wq;  /* mean wait before service */
} MM1Theory;

/* Averages measured by one simulation run over its window. */
typedef struct {
    double arrivals; /* customers arriving in the window */
    double lambda;   /* arrivals divided by the window length */
    double L;        /* time average of the number in system over the window */
    double Lq;       /* time average of the number waiting over the window */
    double busy;     /* fraction of the window during which the server is busy */
    double W;        /* mean time in system of the customers arriving in the window */
    double Wq;       /* mean wait of the customers arriving in the window */
} MM1Run;

/* The closed forms of S01 for arrival rate lambda and service rate mu. Returns 0, or -1 when a rate
 * is not a positive finite number, lambda >= mu or out is NULL. */
int mm1_theory(double lambda, double mu, MM1Theory *out);

/* Simulate an M/M/1 queue that starts empty: discard the first warmup time units, then measure over
 * the next window time units. The pseudo-random numbers are xoshiro256** seeded from seed by
 * splitmix64. Returns 0, or -1 when a rate is not a positive finite number, lambda >= mu, warmup is
 * negative or not finite, window is not a positive finite number, out is NULL or memory runs out. */
int mm1_simulate(double lambda, double mu, double warmup, double window, uint64_t seed,
                 MM1Run *out);

#endif
