/* Figures of docs/theory/06-reliability.md. */
#include "../src/reliability.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

/* S11: equal components in series and in parallel. */
static int size(void)
{
    enum { N = 10, TRIALS = 100000 };
    static double x[N], y[2][N], got[2][N];
    double p[2][N];
    for (int i = 0; i < N; i++) {
        p[0][i] = 0.9;
        p[1][i] = 0.5;
        x[i] = i + 1;
        y[0][i] = reliability_series(p[0], i + 1);
        y[1][i] = reliability_parallel(p[1], i + 1);
        got[0][i] = reliability_simulate(p[0], i + 1, i + 1, TRIALS, (uint64_t)(200 + i));
        got[1][i] = reliability_simulate(p[1], i + 1, 1, TRIALS, (uint64_t)(300 + i));
        fprintf(values, "| reliability-size.svg | %d components | series with p = 0.9: %.5f, simulated "
                        "%.5f; parallel with p = 0.5: %.5f, simulated %.5f |\n",
                i + 1, y[0][i], got[0][i], y[1][i], got[1][i]);
    }
    Series s[4] = {{"series, p = 0.9", x, y[0], N, "#d62728", SVG_LINE},
                   {"series, simulated", x, got[0], N, "#d62728", SVG_DOTS},
                   {"parallel, p = 0.5", x, y[1], N, "#1f77b4", SVG_LINE},
                   {"parallel, simulated", x, got[1], N, "#1f77b4", SVG_DOTS}};
    Chart ch = {"Reliability against the number of components", "number of components",
                "probability that the system works", 0, 10, 0, 1, NULL, 0, 5};
    return svg_plot(fig_path("reliability-size.svg"), &ch, s, 4);
}

/* S12: exponential lifetimes of mean 1. */
static int lifetime(void)
{
    enum { N = 121, C = 4 };
    static const struct {
        const char *name, *color;
        int n, k;
    } systems[C] = {{"three in parallel", "#1f77b4", 3, 1}, {"one component", "#888888", 1, 1},
                    {"two of three", "#2ca02c", 3, 2}, {"three in series", "#d62728", 3, 3}};
    static double t[N], y[C][N];
    Series s[C];
    for (int c = 0; c < C; c++) {
        double mean = 0, half[3];
        for (int i = 0; i < N; i++) {
            t[i] = 0.025 * i;
            double p[3] = {exp(-t[i]), exp(-t[i]), exp(-t[i])};
            y[c][i] = reliability_k_of_n(p, systems[c].n, systems[c].k);
        }
        for (int j = systems[c].k; j <= systems[c].n; j++) {
            mean += 1.0 / j;
        }
        half[0] = half[1] = half[2] = 0.5;
        s[c] = (Series){systems[c].name, t, y[c], N, systems[c].color, SVG_LINE};
        fprintf(values, "| reliability-time.svg | %s | mean lifetime %.4f; still working at t = ln 2 with "
                        "probability %.4f |\n",
                systems[c].name, mean, reliability_k_of_n(half, systems[c].n, systems[c].k));
    }
    Chart ch = {"Reliability over time", "time (mean component lifetimes)",
                "probability that the system still works", 0, 3, 0, 1, "ln 2", log(2), 5};
    return svg_plot(fig_path("reliability-time.svg"), &ch, s, C);
}

int figs_reliability(void)
{
    return size() | lifetime();
}
