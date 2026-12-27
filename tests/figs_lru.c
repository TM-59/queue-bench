/* Figures of docs/theory/03-lru-che.md. */
#include "../src/lru.h"
#include "../src/svg.h"
#include "figs.h"
#include "helpers.h"

#include <math.h>

enum { BIG = 10000 };

static const uint64_t SEED = 20261227;
static const long WARMUP = 100000, REQUESTS = 600000;
static double q[BIG];

static double simulated(int n, int capacity)
{
    double x[R];
    for (int i = 0; i < R; i++) {
        if (lru_simulate(q, n, capacity, WARMUP, REQUESTS, SEED + (uint64_t)i, &x[i]) != 0) {
            return NAN;
        }
    }
    return interval(x, R).mean;
}

/* The exact hit rate, as in tests/test_lru.c. */
static double exact(const double *p, int n, int left, unsigned in, double used, double weight)
{
    if (left == 0) {
        return weight * used;
    }
    double sum = 0;
    for (int i = 0; i < n; i++) {
        if (!(in >> i & 1)) {
            sum += exact(p, n, left - 1, in | 1u << i, used + p[i], weight * p[i] / (1 - used));
        }
    }
    return sum;
}

/* S05: 8 items, every capacity. */
static int small(void)
{
    enum { A = 3, N = 8 };
    static const double alphas[A] = {0, 0.8, 1.2};
    static const char *colors[A] = {"#2ca02c", "#1f77b4", "#d62728"};
    static double x[N - 1], y[A][N - 1], d[A][N - 1];
    static char names[2 * A][48];
    Series s[2 * A];
    for (int a = 0; a < A; a++) {
        zipf_popularity(N, alphas[a], q);
        for (int c = 1; c < N; c++) {
            x[c - 1] = c;
            y[a][c - 1] = exact(q, N, c, 0, 0, 1);
            d[a][c - 1] = simulated(N, c);
            if (c % 3 == 1) {
                fprintf(values, "| lru-small.svg | 8 items, alpha = %.1f, capacity %d | exact %.5f, "
                                "simulated %.5f |\n",
                        alphas[a], c, y[a][c - 1], d[a][c - 1]);
            }
        }
        snprintf(names[2 * a], sizeof names[0], "exact, exponent %.1f", alphas[a]);
        snprintf(names[2 * a + 1], sizeof names[0], "simulated, exponent %.1f", alphas[a]);
        s[2 * a] = (Series){names[2 * a], x, y[a], N - 1, colors[a], SVG_LINE};
        s[2 * a + 1] = (Series){names[2 * a + 1], x, d[a], N - 1, colors[a], SVG_DOTS};
    }
    Chart ch = {"Hit rate of an LRU cache for 8 items", "capacity (items)", "hit rate", 0, 8, 0, 1, NULL,
                0, 4};
    return svg_plot(fig_path("lru-small.svg"), &ch, s, 2 * A);
}

/* S06: 10000 items, capacities from 1 to 5000. */
static int che(void)
{
    enum { A = 2, D = 8, N = 60 };
    static const double alphas[A] = {0.8, 1.2};
    static const char *colors[A] = {"#1f77b4", "#d62728"};
    static const int capacity[D] = {1, 3, 10, 30, 100, 300, 1000, 3000};
    static double x[N], y[A][N], dx[D], d[A][D];
    static char names[2 * A][48];
    Series s[2 * A];
    for (int a = 0; a < A; a++) {
        zipf_popularity(BIG, alphas[a], q);
        for (int i = 0; i < N; i++) {
            int c = (int)lround(pow(10, 3.7 * i / (N - 1)));
            x[i] = log10(c);
            y[a][i] = che_hit_rate(q, BIG, c);
        }
        for (int i = 0; i < D; i++) {
            double h = che_hit_rate(q, BIG, capacity[i]);
            dx[i] = log10(capacity[i]);
            d[a][i] = simulated(BIG, capacity[i]);
            fprintf(values, "| lru-che.svg | 10000 items, alpha = %.1f, capacity %d | approximation "
                            "%.5f, simulated %.5f (%+.2f %%) |\n",
                    alphas[a], capacity[i], h, d[a][i], 100 * (d[a][i] / h - 1));
        }
        snprintf(names[2 * a], sizeof names[0], "Che approximation, exponent %.1f", alphas[a]);
        snprintf(names[2 * a + 1], sizeof names[0], "simulated, exponent %.1f", alphas[a]);
        s[2 * a] = (Series){names[2 * a], x, y[a], N, colors[a], SVG_LINE};
        s[2 * a + 1] = (Series){names[2 * a + 1], dx, d[a], D, colors[a], SVG_DOTS};
    }
    Chart ch = {"Hit rate of an LRU cache for 10000 items", "log10 of the capacity (items)", "hit rate",
                0, 4, 0, 1, NULL, 0, 4};
    return svg_plot(fig_path("lru-che.svg"), &ch, s, 2 * A);
}

int figs_lru(void)
{
    return small() | che();
}
