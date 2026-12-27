/* TCP congestion avoidance: a stub until the checks of tests/test_aimd.c are in place. */
#include "aimd.h"

#include <math.h>

double aimd_periodic(double p)
{
    (void)p;
    return NAN;
}

double aimd_random(double p)
{
    (void)p;
    return NAN;
}

double aimd_simulate(double p, long losses, uint64_t seed)
{
    (void)p;
    (void)losses;
    (void)seed;
    return NAN;
}
