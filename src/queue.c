/* The M/M/1 queue. Not yet implemented: every function refuses its input. */
#include "queue.h"

int mm1_theory(double lambda, double mu, MM1Theory *out)
{
    (void)lambda;
    (void)mu;
    (void)out;
    return -1;
}

int mm1_simulate(double lambda, double mu, double warmup, double window, uint64_t seed,
                 MM1Run *out)
{
    (void)lambda;
    (void)mu;
    (void)warmup;
    (void)window;
    (void)seed;
    (void)out;
    return -1;
}
