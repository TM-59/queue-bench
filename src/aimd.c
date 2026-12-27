/* TCP congestion avoidance: the square root laws and a segment-by-segment simulation. */
#include "aimd.h"
#include "rng.h"

#include <math.h>

enum { WARMUP = 100 }; /* losses discarded at the start */

static int good_loss(double p)
{
    return p > 0 && p < 1;
}

double aimd_periodic(double p)
{
    return good_loss(p) ? sqrt(1.5 / p) : NAN;
}

double aimd_random(double p)
{
    if (!good_loss(p)) {
        return NAN;
    }
    double c = sqrt(2 / 3.14159265358979323846);
    for (double q = 1; q > 1e-17; q /= 4) {
        c *= (1 - q / 4) / (1 - q / 2);
    }
    return c / sqrt(p);
}

double aimd_simulate(double p, long losses, uint64_t seed)
{
    if (!good_loss(p) || losses < 1) {
        return NAN;
    }
    Rng rng;
    rng_seed(&rng, seed);
    double w = sqrt(8 / (3 * p)) / 2, time = 0, sent = 0;
    w = w > 1 ? w : 1;
    for (long k = 0; k < WARMUP + losses; k++) {
        /* the segments up to and including the next one that is lost */
        double run = seed ? ceil(log(rng_uniform(&rng)) / log1p(-p)) : rint(1 / p);
        if (k == WARMUP) {
            time = sent = 0;
        }
        for (double i = 0; i < run; i++) {
            time += 1 / w;
            w += 1 / w;
        }
        sent += run;
        w = w > 2 ? w / 2 : 1;
    }
    return sent / time;
}
