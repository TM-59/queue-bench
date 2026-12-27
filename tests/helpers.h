/* Helpers shared by the test programs and the figure generators: an error that keeps NaN and the
 * confidence intervals of docs/theory/README.md. Include check.h first. */
#ifndef HELPERS_H
#define HELPERS_H

#include <math.h>
#include <stdio.h>

enum { R = 20 }; /* replications of every simulation */
static const double T999 = 3.883; /* Student's t, 0.9995 quantile, 19 degrees of freedom */

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static inline double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

typedef struct {
    double mean, half; /* the 99.9 % interval is mean +- half */
} Interval;

static inline Interval interval(const double *x, int n)
{
    double sum = 0, ss = 0;
    for (int i = 0; i < n; i++) {
        sum += x[i];
    }
    double mean = sum / n;
    for (int i = 0; i < n; i++) {
        ss += (x[i] - mean) * (x[i] - mean);
    }
    Interval iv = {mean, T999 * sqrt(ss / (n - 1)) / sqrt(n)};
    return iv;
}

#ifdef CHECK_H
/* want inside the interval, and the interval no wider than bound on each side. A NaN fails both. */
static inline void check_interval(const char *what, Interval iv, double want, double bound)
{
    printf("  %-30s %12.6f +- %.6f vs %12.6f  (half-width bound %.4f)\n", what, iv.mean, iv.half,
           want, bound);
    CHECK(fabs(iv.mean - want) <= iv.half);
    CHECK(iv.half <= bound);
}
#endif

#endif
