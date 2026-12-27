/* Figures of docs/theory/02-mmc-erlang.md. */
#include "../src/erlang.h"
#include "../src/svg.h"
#include "figs.h"
#include "helpers.h"

#include <math.h>

static const uint64_t SEED = 20261227;
static const long WARMUP = 50000, CUSTOMERS = 500000;
static const char *colors[4] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"};

/* The means over the replications of a queue with mu = 1. */
static int means(int c, double rho, double t, double *wait, double *mean, double *late)
{
    double w[R], m[R], l[R];
    for (int i = 0; i < R; i++) {
        MMcRun run;
        if (mmc_simulate(c, rho * c, 1, WARMUP, CUSTOMERS, t, SEED + (uint64_t)i, &run) != 0) {
            return -1;
        }
        w[i] = run.wait;
        m[i] = run.Wq;
        l[i] = run.late;
    }
    *wait = interval(w, R).mean;
    *mean = interval(m, R).mean;
    *late = interval(l, R).mean;
    return 0;
}

/* S03: the probability of waiting against the load per server. */
static int waiting(void)
{
    enum { C = 4, N = 99, D = 4 };
    static const int servers[C] = {1, 2, 5, 10};
    static const double loads[D] = {0.3, 0.5, 0.7, 0.9};
    static double x[N], y[C][N], dy[C][D];
    static char names[2 * C][48];
    Series s[2 * C];
    for (int k = 0; k < C; k++) {
        for (int i = 0; i < N; i++) {
            x[i] = 0.01 * (i + 1);
            y[k][i] = erlang_c(servers[k], x[i] * servers[k]);
        }
        for (int i = 0; i < D; i++) {
            double mean, late;
            if (means(servers[k], loads[i], 0, &dy[k][i], &mean, &late) != 0) {
                return -1;
            }
            fprintf(values, "| erlang-c.svg | c = %d, rho = %.1f, mu = 1 | waiting probability %.5f, "
                            "simulated %.5f; mean wait %.5f, simulated %.5f |\n",
                    servers[k], loads[i], erlang_c(servers[k], loads[i] * servers[k]), dy[k][i],
                    erlang_c(servers[k], loads[i] * servers[k]) / (servers[k] * (1 - loads[i])), mean);
        }
        snprintf(names[2 * k], sizeof names[0], "Erlang C, %d server%s", servers[k], k ? "s" : "");
        snprintf(names[2 * k + 1], sizeof names[0], "simulated, %d server%s", servers[k], k ? "s" : "");
        s[2 * k] = (Series){names[2 * k], x, y[k], N, colors[k], SVG_LINE};
        s[2 * k + 1] = (Series){names[2 * k + 1], loads, dy[k], D, colors[k], SVG_DOTS};
    }
    Chart ch = {"Probability of waiting for one of c servers", "load per server rho = lambda / (c mu)",
                "probability of waiting", 0, 1, 0, 1, NULL, 0, 5};
    return svg_plot(fig_path("erlang-c.svg"), &ch, s, 2 * C);
}

/* S04: the tail of the wait at rho = 0.8, on a logarithmic axis. */
static int tail(void)
{
    enum { C = 3, D = 9 };
    static const int servers[C] = {1, 2, 5};
    static double lx[C][2], ly[C][2], x[C][D], y[C][D];
    static char names[2 * C][48];
    Series s[2 * C];
    for (int k = 0; k < C; k++) {
        double lambda = 0.8 * servers[k], rate = servers[k] - lambda, end = fmin(10, 3.7 / rate);
        for (int i = 0; i < 2; i++) {
            lx[k][i] = i * end;
            ly[k][i] = log10(mmc_wait_tail(servers[k], lambda, 1, i * end));
        }
        for (int i = 0; i < D; i++) {
            double wait, mean, late;
            x[k][i] = end * i / (D - 1);
            if (means(servers[k], 0.8, x[k][i], &wait, &mean, &late) != 0) {
                return -1;
            }
            y[k][i] = log10(late);
            if (i % 4 == 0) {
                fprintf(values, "| wait-tail.svg | c = %d, rho = 0.8, t = %.3f | P(wait > t) = %.5f, "
                                "simulated %.5f |\n",
                        servers[k], x[k][i], mmc_wait_tail(servers[k], lambda, 1, x[k][i]), late);
            }
        }
        snprintf(names[2 * k], sizeof names[0], "formula, %d server%s", servers[k], k ? "s" : "");
        snprintf(names[2 * k + 1], sizeof names[0], "simulated, %d server%s", servers[k], k ? "s" : "");
        s[2 * k] = (Series){names[2 * k], lx[k], ly[k], 2, colors[k], SVG_LINE};
        s[2 * k + 1] = (Series){names[2 * k + 1], x[k], y[k], D, colors[k], SVG_DOTS};
    }
    Chart ch = {"Distribution of the wait at rho = 0.8", "t (mean service times)",
                "log10 of the probability of waiting longer than t", 0, 10, -2.5, 0, NULL, 0, 5};
    return svg_plot(fig_path("wait-tail.svg"), &ch, s, 2 * C);
}

int figs_erlang(void)
{
    return waiting() | tail();
}
