/* The M/M/1 queue: closed forms and an event-by-event simulation. */
#include "queue.h"

#include <math.h>
#include <stdlib.h>

static int good_rates(double lambda, double mu)
{
    return isfinite(lambda) && isfinite(mu) && lambda > 0 && mu > 0 && lambda < mu;
}

int mm1_theory(double lambda, double mu, MM1Theory *out)
{
    if (!out || !good_rates(lambda, mu)) {
        return -1;
    }
    double rho = lambda / mu;
    out->rho = rho;
    out->L = rho / (1 - rho);
    out->Lq = rho * rho / (1 - rho);
    out->W = 1 / (mu - lambda);
    out->Wq = rho / (mu - lambda);
    return 0;
}

/* xoshiro256** (Blackman and Vigna), its state filled by splitmix64. */
typedef struct {
    uint64_t s[4];
} Rng;

static uint64_t splitmix64(uint64_t *x)
{
    uint64_t z = (*x += 0x9e3779b97f4a7c15u);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
    return z ^ (z >> 31);
}

static uint64_t rotl(uint64_t x, int k)
{
    return (x << k) | (x >> (64 - k));
}

static uint64_t next(Rng *r)
{
    uint64_t *s = r->s, result = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return result;
}

/* An exponential time with the given rate, from u = (top 53 bits + 0.5) / 2^53 in (0, 1). */
static double exponential(Rng *r, double rate)
{
    double u = ((double)(next(r) >> 11) + 0.5) * 0x1.0p-53;
    return -log(u) / rate;
}

/* The departure times still to come, in order, in a ring buffer that grows when full. */
typedef struct {
    double *t;
    size_t cap, head, count;
} Ring;

static int push(Ring *q, double t)
{
    if (q->count == q->cap) {
        size_t cap = q->cap ? 2 * q->cap : 1024;
        double *t2 = malloc(cap * sizeof *t2);
        if (!t2) {
            return -1;
        }
        for (size_t i = 0; i < q->count; i++) {
            t2[i] = q->t[(q->head + i) % q->cap];
        }
        free(q->t);
        q->t = t2;
        q->cap = cap;
        q->head = 0;
    }
    q->t[(q->head + q->count) % q->cap] = t;
    q->count++;
    return 0;
}

/* Add the part of [a, b] inside the window [lo, hi] with n customers in the system. */
static void integrate(double a, double b, double lo, double hi, size_t n, double *area,
                      double *areaq, double *busy)
{
    if (a < lo) {
        a = lo;
    }
    if (b > hi) {
        b = hi;
    }
    if (b <= a || n == 0) {
        return;
    }
    *area += (double)n * (b - a);
    *areaq += (double)(n - 1) * (b - a);
    *busy += b - a;
}

int mm1_simulate(double lambda, double mu, double warmup, double window, uint64_t seed,
                 MM1Run *out)
{
    if (!out || !good_rates(lambda, mu) || !isfinite(warmup) || warmup < 0 || !isfinite(window) ||
        window <= 0) {
        return -1;
    }
    Rng rng;
    for (int i = 0; i < 4; i++) {
        rng.s[i] = splitmix64(&seed);
    }
    const double lo = warmup, hi = warmup + window;
    Ring q = {NULL, 0, 0, 0};
    double now = 0, last = 0, arrival = exponential(&rng, lambda);
    double area = 0, areaq = 0, busy = 0, count = 0, sum_w = 0, sum_wq = 0;
    for (;;) {
        double departure = q.count ? q.t[q.head] : INFINITY;
        double event = arrival <= departure ? arrival : departure;
        if (event > hi) {
            integrate(now, hi, lo, hi, q.count, &area, &areaq, &busy);
            break;
        }
        integrate(now, event, lo, hi, q.count, &area, &areaq, &busy);
        now = event;
        if (arrival <= departure) {
            /* Lindley's recursion: service starts when the customer arrives or the previous one
             * leaves, whichever is later. */
            double start = now > last ? now : last;
            last = start + exponential(&rng, mu);
            if (push(&q, last) != 0) {
                free(q.t);
                return -1;
            }
            if (now >= lo) {
                count++;
                sum_w += last - now;
                sum_wq += start - now;
            }
            arrival = now + exponential(&rng, lambda);
        } else {
            q.head = (q.head + 1) % q.cap;
            q.count--;
        }
    }
    free(q.t);
    out->arrivals = count;
    out->lambda = count / window;
    out->L = area / window;
    out->Lq = areaq / window;
    out->busy = busy / window;
    out->W = count > 0 ? sum_w / count : NAN;
    out->Wq = count > 0 ? sum_wq / count : NAN;
    return 0;
}
