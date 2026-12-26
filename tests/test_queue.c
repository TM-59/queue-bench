/* The M/M/1 queue against its closed forms and Little's law (S01-S02 of
 * docs/theory/01-mm1-little.md). The closed forms, the confidence intervals and the run settings
 * of docs/theory/README.md are written out here, independently of src/queue.c. */
#include "../src/queue.h"
#include "check.h"

#include <math.h>

enum { R = 20, LOADS = 3 };

/* Settings fixed in docs/theory/README.md before the model was written. */
static const uint64_t SEED = 20261226;
static const double WARMUP = 1e4, WINDOW = 5e5;
static const double T999 = 3.883; /* Student's t, 0.9995 quantile, 19 degrees of freedom */
static const double loads[LOADS] = {0.5, 0.8, 0.9};

typedef struct {
    double mean, half; /* the 99.9 % interval is mean +- half */
} Interval;

static Interval interval(const double *x, int n)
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

/* want inside the interval, and the interval no wider than bound on each side. A NaN fails both. */
static void check_interval(const char *what, Interval iv, double want, double bound)
{
    printf("  %-30s %12.6f +- %.6f vs %12.6f  (half-width bound %.4f)\n", what, iv.mean, iv.half,
           want, bound);
    CHECK(fabs(iv.mean - want) <= iv.half);
    CHECK(iv.half <= bound);
}

static void fill_nan(MM1Run *r)
{
    r->arrivals = r->lambda = r->L = r->Lq = r->busy = r->W = r->Wq = NAN;
}

static int finite_run(const MM1Run *r)
{
    return isfinite(r->arrivals) && isfinite(r->lambda) && isfinite(r->L) && isfinite(r->Lq) &&
           isfinite(r->busy) && isfinite(r->W) && isfinite(r->Wq);
}

/* The 20 replications of each load, run once and shared by the tests; good[l] counts those that ran
 * with finite outputs and at least 0.9 lambda WINDOW arrivals. */
static MM1Run runs[LOADS][R];
static int good[LOADS], done;

static void replicate(void)
{
    if (done) {
        return;
    }
    done = 1;
    for (int l = 0; l < LOADS; l++) {
        for (int i = 0; i < R; i++) {
            MM1Run *r = &runs[l][i];
            fill_nan(r);
            int rc = mm1_simulate(loads[l], 1.0, WARMUP, WINDOW, SEED + (uint64_t)i, r);
            good[l] += rc == 0 && finite_run(r) && r->arrivals >= 0.9 * loads[l] * WINDOW;
        }
    }
}

/* S01: mm1_theory against the closed forms. */
static void test_mm1_theory(void)
{
    static const double pairs[4][2] = {{0.5, 1}, {0.8, 1}, {0.9, 1}, {3, 4}};
    int solved = 0;
    for (int k = 0; k < 4; k++) {
        double lambda = pairs[k][0], mu = pairs[k][1], rho = lambda / mu;
        MM1Theory t = {NAN, NAN, NAN, NAN, NAN};
        int rc = mm1_theory(lambda, mu, &t);
        printf("  lambda = %g, mu = %g\n", lambda, mu);
        CHECK(rc == 0);
        CHECK_REL(t.rho, rho, 1e-12);
        CHECK_REL(t.L, rho / (1 - rho), 1e-12);
        CHECK_REL(t.Lq, rho * rho / (1 - rho), 1e-12);
        CHECK_REL(t.W, 1 / (mu - lambda), 1e-12);
        CHECK_REL(t.Wq, rho / (mu - lambda), 1e-12);
        solved += rc == 0;
    }
    CHECK(solved == 4);
}

/* S01: the simulated W and L against 1/(mu - lambda) and rho/(1 - rho). */
static void test_mm1_mean_time(void)
{
    replicate();
    for (int l = 0; l < LOADS; l++) {
        double rho = loads[l], W = 1 / (1 - rho), L = rho / (1 - rho), w[R], n[R];
        for (int i = 0; i < R; i++) {
            w[i] = runs[l][i].W;
            n[i] = runs[l][i].L;
        }
        printf("  rho = %.1f: %d of %d replications ran\n", rho, good[l], R);
        check_interval("mean time in system W", interval(w, R), W, 0.05 * W);
        check_interval("mean number in system L", interval(n, R), L, 0.05 * L);
        CHECK(good[l] == R);
    }
}

/* S02: L = lambda W, Lq = lambda Wq and a busy fraction of rho. */
static void test_little_law(void)
{
    replicate();
    for (int l = 0; l < LOADS; l++) {
        double rho = loads[l], L = rho / (1 - rho), d[R], dq[R], b[R];
        for (int i = 0; i < R; i++) {
            const MM1Run *r = &runs[l][i];
            d[i] = r->L - r->lambda * r->W;
            dq[i] = r->Lq - r->lambda * r->Wq;
            b[i] = r->busy;
        }
        printf("  rho = %.1f: %d of %d replications ran\n", rho, good[l], R);
        check_interval("L - lambda W", interval(d, R), 0, 0.01 * L);
        check_interval("Lq - lambda Wq", interval(dq, R), 0, 0.01 * L);
        check_interval("busy fraction", interval(b, R), rho, 0.01 * rho);
        CHECK(good[l] == R);
    }
}

/* Bad input is refused, and the refusals count only together with good input being solved. */
static void test_rejects_bad_input(void)
{
    MM1Theory t;
    MM1Run r;
    int refused = 0, bad = 0;
#define BAD(call)                                                                                  \
    do {                                                                                           \
        bad++;                                                                                     \
        refused += (call) == -1;                                                                   \
    } while (0)
    BAD(mm1_theory(0, 1, &t));
    BAD(mm1_theory(-1, 1, &t));
    BAD(mm1_theory(1, 1, &t));
    BAD(mm1_theory(1.5, 1, &t));
    BAD(mm1_theory(NAN, 1, &t));
    BAD(mm1_theory(0.5, 0, &t));
    BAD(mm1_theory(0.5, INFINITY, &t));
    BAD(mm1_theory(0.5, 1, NULL));
    BAD(mm1_simulate(0, 1, 10, 1000, 1, &r));
    BAD(mm1_simulate(1, 1, 10, 1000, 1, &r));
    BAD(mm1_simulate(0.5, -1, 10, 1000, 1, &r));
    BAD(mm1_simulate(NAN, 1, 10, 1000, 1, &r));
    BAD(mm1_simulate(0.5, 1, -1, 1000, 1, &r));
    BAD(mm1_simulate(0.5, 1, NAN, 1000, 1, &r));
    BAD(mm1_simulate(0.5, 1, 10, 0, 1, &r));
    BAD(mm1_simulate(0.5, 1, 10, INFINITY, 1, &r));
    BAD(mm1_simulate(0.5, 1, 10, 1000, 1, NULL));
#undef BAD
    fill_nan(&r);
    int solved = (mm1_theory(0.5, 1, &t) == 0 && isfinite(t.W)) +
                 (mm1_simulate(0.5, 1, 10, 1000, 1, &r) == 0 && finite_run(&r));
    printf("  %d of %d bad calls refused, %d of 2 good calls solved\n", refused, bad, solved);
    CHECK(refused == bad && bad == 17 && solved == 2);
}

int main(void)
{
    RUN(test_mm1_theory);
    RUN(test_mm1_mean_time);
    RUN(test_little_law);
    RUN(test_rejects_bad_input);
    CHECK_DONE();
}
