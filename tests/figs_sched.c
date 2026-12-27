/* Figures of docs/theory/04-scheduling.md. */
#include "../src/rng.h"
#include "../src/sched.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { MANY = 2000 };

static Job jobs[MANY];
static double wait[MANY];

static double mean_wait(Policy policy, int n)
{
    double sum = 0;
    if (sched_run(policy, jobs, n, 0.1, wait) != 0) {
        return NAN;
    }
    for (int i = 0; i < n; i++) {
        sum += wait[i];
    }
    return sum / n;
}

/* S07: jobs ready together. */
static int batch(void)
{
    enum { D = 6, RUNS = 400 };
    static const int sizes[D] = {5, 10, 20, 30, 40, 50};
    static double x[D], y[3][D], lx[2] = {1, 50}, ly[2][2] = {{0, 49 / 2.0}, {0, 49 / 4.0}};
    static const Policy policies[3] = {SCHED_FCFS, SCHED_SJF, SCHED_RR};
    Rng rng;
    rng_seed(&rng, 20261227);
    for (int k = 0; k < D; k++) {
        x[k] = sizes[k];
        for (int r = 0; r < RUNS; r++) {
            for (int i = 0; i < sizes[k]; i++) {
                jobs[i] = (Job){0, rng_exponential(&rng, 1)};
            }
            for (int p = 0; p < 3; p++) {
                y[p][k] += mean_wait(policies[p], sizes[k]) / RUNS;
            }
        }
        fprintf(values, "| sched-batch.svg | %d jobs ready together | mean wait %.3f first come first "
                        "served (expected %.3f), %.3f shortest job first (expected %.3f), %.3f round "
                        "robin |\n",
                sizes[k], y[0][k], (sizes[k] - 1) / 2.0, y[1][k], (sizes[k] - 1) / 4.0, y[2][k]);
    }
    Series s[5] = {{"round robin, quantum 0.1", x, y[2], D, "#2ca02c", SVG_LINE},
                   {"(n - 1) / 2", lx, ly[0], 2, "#d62728", SVG_LINE},
                   {"first come first served", x, y[0], D, "#d62728", SVG_DOTS},
                   {"(n - 1) / 4", lx, ly[1], 2, "#1f77b4", SVG_LINE},
                   {"shortest job first", x, y[1], D, "#1f77b4", SVG_DOTS}};
    Chart ch = {"Mean wait of jobs that are ready together", "number of jobs n",
                "mean wait (mean processor times)", 0, 50, 0, 30, NULL, 0, 5};
    return svg_plot(fig_path("sched-batch.svg"), &ch, s, 5);
}

/* S08: jobs arriving at random. */
static int load(void)
{
    enum { D = 9, N = 91, RUNS = 100 };
    static double x[D], y[4][D], lx[N], ly[N];
    static const char *names[4] = {"first come first served", "shortest job first",
                                   "shortest remaining time", "round robin, quantum 0.1"};
    static const char *colors[4] = {"#d62728", "#1f77b4", "#9467bd", "#2ca02c"};
    Rng rng;
    Series s[5] = {{"M/M/1: rho / (1 - rho)", lx, ly, N, "#888888", SVG_LINE}};
    rng_seed(&rng, 20261228);
    for (int i = 0; i < N; i++) {
        lx[i] = 0.01 * i;
        ly[i] = lx[i] / (1 - lx[i]);
    }
    for (int k = 0; k < D; k++) {
        x[k] = 0.1 * (k + 1);
        for (int r = 0; r < RUNS; r++) {
            double now = 0;
            for (int i = 0; i < MANY; i++) {
                now += rng_exponential(&rng, x[k]);
                jobs[i] = (Job){now, rng_exponential(&rng, 1)};
            }
            for (int p = 0; p < 4; p++) {
                y[p][k] += mean_wait((Policy)p, MANY) / RUNS;
            }
        }
        fprintf(values, "| sched-load.svg | load %.1f, 2000 jobs | mean wait %.3f first come first served, "
                        "%.3f shortest job first, %.3f shortest remaining time, %.3f round robin; M/M/1 "
                        "%.3f |\n",
                x[k], y[0][k], y[1][k], y[2][k], y[3][k], x[k] / (1 - x[k]));
    }
    s[1] = (Series){names[SCHED_RR], x, y[SCHED_RR], D, colors[SCHED_RR], SVG_LINE};
    for (int p = 0; p < 3; p++) {
        s[p + 2] = (Series){names[p], x, y[p], D, colors[p], SVG_DOTS};
    }
    Chart ch = {"Mean wait of jobs that arrive at random", "load rho", "mean wait (mean processor times)",
                0, 1, 0, 10, NULL, 0, 5};
    return svg_plot(fig_path("sched-load.svg"), &ch, s, 5);
}

int figs_sched(void)
{
    return batch() | load();
}
