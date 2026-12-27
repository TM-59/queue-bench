/* Figures of docs/theory/05-aimd.md. */
#include "../src/aimd.h"
#include "../src/rng.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { POINTS = 4000 };

/* The window over the first round trips for p = 0.001. The rule is that of aimd_simulate, which does
 * not keep the window. Returns the number of points. */
static int window(double p, uint64_t seed, double *t, double *w)
{
    Rng rng;
    double now = 0, size = sqrt(8 / (3 * p)) / 2;
    int n = 0;
    rng_seed(&rng, seed);
    while (now < 200 && n + 40 < POINTS) {
        double run = seed ? ceil(log(rng_uniform(&rng)) / log1p(-p)) : rint(1 / p);
        for (double i = 0; i < run && now < 200; i++) {
            if (fmod(i, 40) < 0.5) {
                t[n] = now;
                w[n++] = size;
            }
            now += 1 / size;
            size += 1 / size;
        }
        t[n] = fmin(now, 200);
        w[n++] = size;
        size = fmax(size / 2, 1);
    }
    return n;
}

/* S09: the sawtooth. */
static int sawtooth(void)
{
    static double t[2][POINTS], w[2][POINTS];
    int n = window(1e-3, 0, t[0], w[0]), m = window(1e-3, 3, t[1], w[1]);
    double low = INFINITY, high = 0;
    for (int i = 0; i < n; i++) {
        low = fmin(low, w[0][i]);
        high = fmax(high, w[0][i]);
    }
    fprintf(values, "| aimd-window.svg | p = 0.001, periodic losses | window between %.2f and %.2f "
                    "segments; W / 2 = %.2f, W = %.2f |\n",
            low, high, sqrt(8 / 3e-3) / 2, sqrt(8 / 3e-3));
    Series s[2] = {{"random losses", t[1], w[1], m, "#d62728", SVG_LINE},
                   {"periodic losses", t[0], w[0], n, "#1f77b4", SVG_LINE}};
    Chart ch = {"Congestion window at a loss rate of 0.001", "time (round trips)", "window (segments)",
                0, 200, 0, 100, NULL, 0, 5};
    return svg_plot(fig_path("aimd-window.svg"), &ch, s, 2);
}

/* S10: the throughput times sqrt(p), which the two laws make a constant. */
static int throughput(void)
{
    enum { D = 7 };
    static double lx[2] = {-4, -1}, ly[2][2], x[D], y[2][D];
    for (int i = 0; i < 2; i++) {
        ly[0][i] = aimd_periodic(1e-4) * 1e-2;
        ly[1][i] = aimd_random(1e-4) * 1e-2;
    }
    for (int k = 0; k < D; k++) {
        x[k] = -4 + 0.5 * k;
        double p = pow(10, x[k]), even = aimd_simulate(p, 200, 0);
        double odd = aimd_simulate(p, k == 0 ? 10000 : 30000, (uint64_t)(20 + k));
        y[0][k] = even * sqrt(p);
        y[1][k] = odd * sqrt(p);
        fprintf(values, "| aimd-throughput.svg | p = %.3g | periodic losses %.3f segments per round trip "
                        "(law %.3f), random losses %.3f (law %.3f) |\n",
                p, even, aimd_periodic(p), odd, aimd_random(p));
    }
    Series s[4] = {{"sqrt(3 / 2) = 1.2247", lx, ly[0], 2, "#1f77b4", SVG_LINE},
                   {"simulated, periodic losses", x, y[0], D, "#1f77b4", SVG_DOTS},
                   {"1.3098", lx, ly[1], 2, "#d62728", SVG_LINE},
                   {"simulated, random losses", x, y[1], D, "#d62728", SVG_DOTS}};
    Chart ch = {"Throughput times the square root of the loss rate", "log10 of the loss rate p",
                "throughput * sqrt(p) (segments per round trip)", -4, -1, 1, 1.5, NULL, 0, 5};
    return svg_plot(fig_path("aimd-throughput.svg"), &ch, s, 4);
}

int figs_aimd(void)
{
    return sawtooth() | throughput();
}
