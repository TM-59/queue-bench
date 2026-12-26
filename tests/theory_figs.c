/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Every average is computed by src/queue.c with the settings of docs/theory/README.md; nothing is
 * drawn by hand. */
#include "../src/queue.h"
#include "../src/svg.h"

#include <math.h>
#include <stdio.h>

enum { R = 20, NRHO = 9, NLINE = 87 };

static const uint64_t SEED = 20261226;
static const double WARMUP = 1e4, WINDOW = 5e5;
static const double T999 = 3.883;

static char dir[512];
static FILE *values;

static const char *path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

/* Mean and 99.9 % half-width of n values. */
static void interval(const double *x, int n, double *mean, double *half)
{
    double sum = 0, ss = 0;
    for (int i = 0; i < n; i++) {
        sum += x[i];
    }
    *mean = sum / n;
    for (int i = 0; i < n; i++) {
        ss += (x[i] - *mean) * (x[i] - *mean);
    }
    *half = T999 * sqrt(ss / (n - 1)) / sqrt(n);
}

static int replicate(double rho, MM1Run runs[R])
{
    for (int i = 0; i < R; i++) {
        if (mm1_simulate(rho, 1.0, WARMUP, WINDOW, SEED + (uint64_t)i, &runs[i]) != 0) {
            return -1;
        }
    }
    return 0;
}

/* S01: the mean time in system against the load. */
static int mean_time(void)
{
    static MM1Run runs[R];
    double rho[NRHO], w[NRHO], lo[NRHO], hi[NRHO], lx[NLINE], ly[NLINE];
    for (int k = 0; k < NRHO; k++) {
        double x[R], n[R], mean, half, lmean, lhalf;
        rho[k] = 0.1 * (k + 1);
        if (replicate(rho[k], runs) != 0) {
            return -1;
        }
        for (int i = 0; i < R; i++) {
            x[i] = runs[i].W;
            n[i] = runs[i].L;
        }
        interval(x, R, &mean, &half);
        interval(n, R, &lmean, &lhalf);
        w[k] = mean;
        lo[k] = mean - half;
        hi[k] = mean + half;
        fprintf(values,
                "| mean-time.svg | rho = %.1f, mu = 1, 20 replications | W = %.6f +- %.6f (theory "
                "%.6f); L = %.6f +- %.6f (theory %.6f) |\n",
                rho[k], mean, half, 1 / (1 - rho[k]), lmean, lhalf, rho[k] / (1 - rho[k]));
    }
    for (int i = 0; i < NLINE; i++) {
        lx[i] = 0.05 + 0.01 * i;
        ly[i] = 1 / (1 - lx[i]);
    }
    Series s[4] = {{"1 / (mu - lambda)", lx, ly, NLINE, "#1f77b4", SVG_LINE},
                   {"mm1_simulate, mean of 20 runs", rho, w, NRHO, "#d62728", SVG_DOTS},
                   {"99.9 % interval, upper end", rho, hi, NRHO, "#f4a3a3", SVG_DOTS},
                   {"99.9 % interval, lower end", rho, lo, NRHO, "#f4a3a3", SVG_DOTS}};
    Chart ch = {"Mean time in system of an M/M/1 queue", "load rho = lambda / mu",
                "mean time in system W (mean service times)", 0, 1, 0, 12, NULL, 0, 5};
    return svg_plot(path("mean-time.svg"), &ch, s, 4);
}

/* S02: the time-average number in system against lambda W, replication by replication. */
static int little(void)
{
    static const double loads[3] = {0.5, 0.8, 0.9};
    static const char *colors[3] = {"#2ca02c", "#ff7f0e", "#d62728"};
    static const char *names[3] = {"replications, rho = 0.5", "replications, rho = 0.8",
                                   "replications, rho = 0.9"};
    static MM1Run runs[R];
    static double x[3][R], y[3][R];
    double line[2] = {0, 11};
    Series s[4] = {{"L = lambda W", line, line, 2, "#1f77b4", SVG_LINE}};
    for (int l = 0; l < 3; l++) {
        double d[R], b[R], mean, half, bmean, bhalf, worst = 0;
        if (replicate(loads[l], runs) != 0) {
            return -1;
        }
        for (int i = 0; i < R; i++) {
            x[l][i] = runs[i].lambda * runs[i].W;
            y[l][i] = runs[i].L;
            d[i] = runs[i].L - x[l][i];
            b[i] = runs[i].busy;
            double rel = fabs(d[i]) / runs[i].L;
            worst = rel <= worst ? worst : rel;
        }
        interval(d, R, &mean, &half);
        interval(b, R, &bmean, &bhalf);
        fprintf(values,
                "| little.svg | rho = %.1f, mu = 1, 20 replications | L - lambda W = %.7f +- %.7f, "
                "largest abs(L - lambda W) / L in one replication %.1e; busy fraction %.6f +- %.6f |\n",
                loads[l], mean, half, worst, bmean, bhalf);
        Series p = {names[l], x[l], y[l], R, colors[l], SVG_DOTS};
        s[l + 1] = p;
    }
    Chart ch = {"Little's law, replication by replication", "measured arrival rate x mean time in system",
                "time-average number in system L", 0, 11, 0, 11, NULL, 0, 11};
    return svg_plot(path("little.svg"), &ch, s, 4);
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s <figures directory>\n", argv[0]);
        return 2;
    }
    snprintf(dir, sizeof dir, "%s", argv[1]);
    values = fopen(path("values.md"), "w");
    if (!values) {
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); do not "
                    "edit by hand.\n\n| Figure | Point | Value |\n|---|---|---|\n");
    int rc = mean_time() | little();
    return (fclose(values) == 0 && rc == 0) ? 0 : 1;
}
