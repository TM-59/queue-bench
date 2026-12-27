/* The M/M/c queue: the Erlang C formula and a customer-by-customer simulation. */
#include "erlang.h"
#include "rng.h"

#include <math.h>
#include <stdlib.h>

double erlang_c(int c, double a)
{
    if (c < 1 || !(a > 0) || !(a < c)) {
        return NAN;
    }
    double b = 1; /* Erlang B for 0, 1, ..., c servers */
    for (int n = 1; n <= c; n++) {
        b = a * b / (n + a * b);
    }
    return b / (1 - a / c * (1 - b));
}

static int good_queue(int c, double lambda, double mu)
{
    return c >= 1 && isfinite(lambda) && isfinite(mu) && lambda > 0 && mu > 0 && lambda < c * mu;
}

int mmc_theory(int c, double lambda, double mu, MMcTheory *out)
{
    if (!out || !good_queue(c, lambda, mu)) {
        return -1;
    }
    out->rho = lambda / (c * mu);
    out->wait = erlang_c(c, lambda / mu);
    out->Lq = out->wait * out->rho / (1 - out->rho);
    out->Wq = out->wait / (c * mu - lambda);
    out->L = out->Lq + lambda / mu;
    out->W = out->Wq + 1 / mu;
    return 0;
}

double mmc_wait_tail(int c, double lambda, double mu, double t)
{
    if (!good_queue(c, lambda, mu) || !(t >= 0)) {
        return NAN;
    }
    return erlang_c(c, lambda / mu) * exp(-(c * mu - lambda) * t);
}

int mmc_simulate(int c, double lambda, double mu, long warmup, long customers, double t,
                 uint64_t seed, MMcRun *out)
{
    if (!out || !good_queue(c, lambda, mu) || !(t >= 0) || warmup < 0 || customers < 1) {
        return -1;
    }
    double *ready = calloc((size_t)c, sizeof *ready); /* when each server becomes free */
    if (!ready) {
        return -1;
    }
    Rng rng;
    rng_seed(&rng, seed);
    double now = 0, sum = 0;
    long waited = 0, late = 0;
    for (long i = 0; i < warmup + customers; i++) {
        now += rng_exponential(&rng, lambda);
        int first = 0;
        for (int k = 1; k < c; k++) {
            if (ready[k] < ready[first]) {
                first = k;
            }
        }
        double wait = ready[first] > now ? ready[first] - now : 0;
        ready[first] = now + wait + rng_exponential(&rng, mu);
        if (i >= warmup) {
            waited += wait > 0;
            late += wait > t;
            sum += wait;
        }
    }
    free(ready);
    out->wait = (double)waited / (double)customers;
    out->Wq = sum / (double)customers;
    out->late = (double)late / (double)customers;
    return 0;
}
