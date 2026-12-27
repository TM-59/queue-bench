/* Hit rates of an LRU cache: the Che approximation and a request-by-request simulation. */
#include "lru.h"
#include "rng.h"

#include <math.h>
#include <stdlib.h>

int zipf_popularity(int n, double alpha, double *q)
{
    if (n < 1 || !isfinite(alpha) || alpha < 0 || !q) {
        return -1;
    }
    double sum = 0;
    for (int i = n - 1; i >= 0; i--) { /* smallest first, for the rounding */
        q[i] = pow(i + 1, -alpha);
        sum += q[i];
    }
    for (int i = 0; i < n; i++) {
        q[i] /= sum;
    }
    return 0;
}

static int good_cache(const double *q, int n, int capacity)
{
    if (!q || capacity < 1 || capacity >= n) {
        return 0;
    }
    for (int i = 0; i < n; i++) {
        if (!(q[i] > 0) || !isfinite(q[i])) {
            return 0;
        }
    }
    return 1;
}

/* The expected number of different items requested in a time t. */
static double different(const double *q, int n, double t)
{
    double sum = 0;
    for (int i = 0; i < n; i++) {
        sum -= expm1(-q[i] * t);
    }
    return sum;
}

double che_time(const double *q, int n, int capacity)
{
    if (!good_cache(q, n, capacity)) {
        return NAN;
    }
    double lo = 0, hi = capacity;
    while (different(q, n, hi) < capacity) {
        lo = hi;
        hi *= 2;
        if (!isfinite(hi)) {
            return NAN;
        }
    }
    for (;;) {
        double mid = lo + (hi - lo) / 2;
        if (mid <= lo || mid >= hi) {
            return mid;
        }
        if (different(q, n, mid) < capacity) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
}

double che_hit_rate(const double *q, int n, int capacity)
{
    double t = che_time(q, n, capacity), sum = 0;
    if (isnan(t)) {
        return NAN;
    }
    for (int i = 0; i < n; i++) {
        sum -= q[i] * expm1(-q[i] * t);
    }
    return sum;
}

/* Walker's alias table: column i is item i with probability keep[i], else item other[i]. */
static void alias_table(const double *q, int n, double *keep, int *other, int *stack)
{
    int small = 0, large = n; /* items below the mean from the left, the others from the right */
    for (int i = 0; i < n; i++) {
        keep[i] = q[i] * n;
        other[i] = i;
        stack[keep[i] < 1 ? small++ : --large] = i;
    }
    while (small > 0 && large < n) {
        int s = stack[--small], l = stack[large];
        other[s] = l;
        keep[l] -= 1 - keep[s];
        if (keep[l] < 1) {
            large++;
            stack[small++] = l;
        }
    }
    while (small > 0) { /* what rounding leaves over */
        keep[stack[--small]] = 1;
    }
}

/* The items of the cache in the order of their last use; entry n is both ends of the list. */
typedef struct {
    int *newer, *older;
    int n;
} List;

static void detach(List *l, int i)
{
    l->older[l->newer[i]] = l->older[i];
    l->newer[l->older[i]] = l->newer[i];
}

static void put_first(List *l, int i)
{
    int first = l->older[l->n];
    l->older[i] = first;
    l->newer[i] = l->n;
    l->newer[first] = i;
    l->older[l->n] = i;
}

int lru_simulate(const double *q, int n, int capacity, long warmup, long requests, uint64_t seed,
                 double *hit)
{
    if (!hit || !good_cache(q, n, capacity) || warmup < 0 || requests < 1) {
        return -1;
    }
    size_t size = (size_t)n + 1;
    double *keep = malloc(size * sizeof *keep);
    int *work = malloc(4 * size * sizeof *work);
    if (!keep || !work) {
        free(keep);
        free(work);
        return -1;
    }
    int *other = work, *inside = work + size; /* the stack of the alias table, then a flag per item */
    List l = {work + 2 * size, work + 3 * size, n};
    alias_table(q, n, keep, other, inside);
    for (int i = 0; i < n; i++) {
        inside[i] = 0;
    }
    l.newer[n] = l.older[n] = n;
    Rng rng;
    rng_seed(&rng, seed);
    int held = 0;
    long hits = 0;
    for (long k = 0; k < warmup + requests; k++) {
        double u = rng_uniform(&rng) * n;
        int i = (int)u < n ? (int)u : n - 1;
        if (u - i >= keep[i]) {
            i = other[i];
        }
        if (inside[i]) {
            hits += k >= warmup;
            detach(&l, i);
        } else {
            if (held == capacity) {
                int last = l.newer[n];
                detach(&l, last);
                inside[last] = 0;
            } else {
                held++;
            }
            inside[i] = 1;
        }
        put_first(&l, i);
    }
    free(keep);
    free(work);
    *hit = (double)hits / (double)requests;
    return 0;
}
