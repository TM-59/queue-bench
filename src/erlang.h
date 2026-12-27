/* The M/M/c queue: the Erlang C formula and a simulation (docs/theory/02-mmc-erlang.md). */
#ifndef ERLANG_H
#define ERLANG_H

#include <stdint.h>

/* Steady-state averages of an M/M/c queue. */
typedef struct {
    double rho;  /* load per server, lambda / (c mu) */
    double wait; /* probability that a customer waits (Erlang C) */
    double Lq;   /* mean number waiting */
    double Wq;   /* mean wait, over all customers */
    double L;    /* mean number in system */
    double W;    /* mean time in system */
} MMcTheory;

/* Averages over the customers counted by one simulation run. */
typedef struct {
    double wait; /* fraction of customers that wait */
    double Wq;   /* mean wait, over all customers */
    double late; /* fraction of customers that wait longer than the given time */
} MMcRun;

/* The Erlang C formula: the probability that a customer finds all c servers busy when the offered
 * load is a = lambda / mu. NaN when c < 1 or a is not in (0, c). */
double erlang_c(int c, double a);

/* The closed forms of S03. Returns 0, or -1 when a rate is not a positive finite number, c < 1,
 * lambda >= c mu or out is NULL. */
int mmc_theory(int c, double lambda, double mu, MMcTheory *out);

/* The probability that a customer waits longer than t >= 0 (S04); NaN for input mmc_theory refuses
 * and for t < 0. */
double mmc_wait_tail(int c, double lambda, double mu, double t);

/* Simulate an M/M/c queue that starts empty, first come first served: discard the first warmup
 * customers, then count the next customers. late is measured against the time t. Returns 0, or -1 for
 * input mmc_theory refuses, t < 0, warmup < 0, customers < 1 or when memory runs out. */
int mmc_simulate(int c, double lambda, double mu, long warmup, long customers, double t,
                 uint64_t seed, MMcRun *out);

#endif
