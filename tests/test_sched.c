/* Scheduling policies against exhaustive search and closed forms (S07-S08 of
 * docs/theory/04-scheduling.md). */
#include "../src/rng.h"
#include "../src/sched.h"
#include "check.h"
#include "helpers.h"

#include <math.h>
#include <stdlib.h>

enum { MAXJOBS = 50 };

static double mean(const double *x, int n)
{
    double sum = 0;
    for (int i = 0; i < n; i++) {
        sum += x[i];
    }
    return sum / n;
}

/* The mean wait under a policy, NaN when the run fails. */
static double run(Policy policy, const Job *jobs, int n, double quantum)
{
    double wait[MAXJOBS];
    return sched_run(policy, jobs, n, quantum, wait) == 0 ? mean(wait, n) : NAN;
}

/* n jobs with exponential bursts of mean 1, ready together or arriving at the given rate. */
static void workload(Rng *rng, Job *jobs, int n, double rate)
{
    double now = 0;
    for (int i = 0; i < n; i++) {
        now += rate > 0 ? rng_exponential(rng, rate) : 0;
        jobs[i] = (Job){now, rng_exponential(rng, 1)};
    }
}

/* The least mean wait over every order of jobs that are ready together. */
static double least(const Job *jobs, int n, unsigned done, double now, double sum)
{
    if (done == (1u << n) - 1) {
        return sum / n;
    }
    double best = INFINITY;
    for (int i = 0; i < n; i++) {
        if (!(done >> i & 1)) {
            best = fmin(best, least(jobs, n, done | 1u << i, now + jobs[i].burst, sum + now));
        }
    }
    return best;
}

static int ascending(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* The textbook case: bursts 100, 10, 10 ready together; waits worked out by hand. */
static void test_sched_by_hand(void)
{
    static const Job together[3] = {{0, 100}, {0, 10}, {0, 10}}, later[3] = {{0, 100}, {10, 10}, {10, 10}};
    double w[3];
    CHECK(sched_run(SCHED_FCFS, together, 3, 0, w) == 0 && w[0] == 0 && w[1] == 100 && w[2] == 110);
    CHECK(sched_run(SCHED_SJF, together, 3, 0, w) == 0 && w[0] == 20 && w[1] == 0 && w[2] == 10);
    CHECK(sched_run(SCHED_SJF, later, 3, 0, w) == 0 && w[0] == 0 && w[1] == 90 && w[2] == 100);
    CHECK(sched_run(SCHED_SRTF, later, 3, 0, w) == 0 && w[0] == 20 && w[1] == 0 && w[2] == 10);
    /* quantum 10: A B C A... with A alone from 30 on */
    CHECK(sched_run(SCHED_RR, together, 3, 10, w) == 0 && w[0] == 20 && w[1] == 10 && w[2] == 20);
}

/* S07: jobs ready together. Shortest job first is the best of all orders, has the closed form, and
 * lies below first come first served and round robin on every workload. */
static void test_sjf_is_least(void)
{
    enum { SMALL = 7 };
    Rng rng;
    Job jobs[MAXJOBS];
    double err = 0, form = 0, sum[3] = {0, 0, 0};
    int below = 0;
    rng_seed(&rng, 20261227);
    for (int k = 0; k < 200; k++) {
        workload(&rng, jobs, SMALL, 0);
        err = worse(err, fabs(run(SCHED_SJF, jobs, SMALL, 0) / least(jobs, SMALL, 0, 0, 0) - 1));
    }
    for (int k = 0; k < 1000; k++) {
        double p[MAXJOBS], want = 0;
        workload(&rng, jobs, MAXJOBS, 0);
        for (int i = 0; i < MAXJOBS; i++) {
            p[i] = jobs[i].burst;
        }
        qsort(p, MAXJOBS, sizeof p[0], ascending);
        for (int i = 0; i < MAXJOBS; i++) {
            want += (MAXJOBS - 1 - i) * p[i] / MAXJOBS;
        }
        double sjf = run(SCHED_SJF, jobs, MAXJOBS, 0), fcfs = run(SCHED_FCFS, jobs, MAXJOBS, 0);
        double rr = run(SCHED_RR, jobs, MAXJOBS, 0.1);
        form = worse(form, fabs(sjf / want - 1));
        below += sjf < fcfs && sjf < rr;
        sum[0] += sjf / 1000;
        sum[1] += fcfs / 1000;
        sum[2] += rr / 1000;
    }
    printf("  50 jobs, mean wait: SJF %.3f, FCFS %.3f, round robin %.3f; SJF below both in %d of 1000\n",
           sum[0], sum[1], sum[2], below);
    CHECK_LE(err, 1e-12);
    CHECK_LE(form, 1e-12);
    CHECK(below == 1000);
}

/* S08: jobs arriving over time at 80 % load. Shortest remaining time first is never above the other
 * policies; shortest job first is below first come first served and round robin on average. */
static void test_srtf_is_least(void)
{
    Rng rng;
    Job jobs[MAXJOBS];
    double sum[4] = {0, 0, 0, 0};
    int never = 0;
    rng_seed(&rng, 20261228);
    for (int k = 0; k < 2000; k++) {
        double w[4];
        workload(&rng, jobs, MAXJOBS, 0.8);
        for (int p = 0; p < 4; p++) {
            w[p] = run((Policy)p, jobs, MAXJOBS, 0.1);
            sum[p] += w[p] / 2000;
        }
        never += w[SCHED_SRTF] <= w[SCHED_FCFS] + 1e-12 && w[SCHED_SRTF] <= w[SCHED_SJF] + 1e-12 &&
                 w[SCHED_SRTF] <= w[SCHED_RR] + 1e-12;
    }
    printf("  mean wait: FCFS %.3f, SJF %.3f, SRTF %.3f, round robin %.3f; SRTF never above in %d of 2000\n",
           sum[SCHED_FCFS], sum[SCHED_SJF], sum[SCHED_SRTF], sum[SCHED_RR], never);
    CHECK(never == 2000);
    CHECK(sum[SCHED_SJF] < sum[SCHED_FCFS]);
    CHECK(sum[SCHED_SJF] < sum[SCHED_RR]);
}

/* S08: round robin with a small quantum shares the processor equally: job k ends at
 * sum_j min(p_j, p_k), up to n - 1 quanta. */
static void test_round_robin_shares(void)
{
    static const double quanta[3] = {0.1, 0.01, 0.001};
    Rng rng;
    Job jobs[MAXJOBS];
    double wait[MAXJOBS];
    rng_seed(&rng, 20261229);
    for (int q = 0; q < 3; q++) {
        double worst = 0;
        for (int k = 0; k < 100; k++) {
            workload(&rng, jobs, MAXJOBS, 0);
            int rc = sched_run(SCHED_RR, jobs, MAXJOBS, quanta[q], wait);
            for (int i = 0; i < MAXJOBS; i++) {
                double end = 0;
                for (int j = 0; j < MAXJOBS; j++) {
                    end += fmin(jobs[i].burst, jobs[j].burst);
                }
                worst = worse(worst, rc == 0 ? fabs(wait[i] + jobs[i].burst - end) : NAN);
            }
        }
        CHECK_LE(worst, (MAXJOBS - 1) * quanta[q]);
    }
}

/* Bad input is refused and a good run is solved. */
static void test_sched_refuses(void)
{
    static const Job good[2] = {{0, 1}, {0.5, 1}}, late[2] = {{-1, 1}, {0, 1}}, empty[2] = {{0, 0}, {0, 1}};
    double w[2];
    CHECK(sched_run(SCHED_FCFS, good, 0, 0, w) == -1 && sched_run(SCHED_FCFS, NULL, 2, 0, w) == -1 &&
          sched_run(SCHED_FCFS, good, 2, 0, NULL) == -1 && sched_run(SCHED_RR, good, 2, 0, w) == -1 &&
          sched_run((Policy)9, good, 2, 0, w) == -1);
    CHECK(sched_run(SCHED_SJF, late, 2, 0, w) == -1 && sched_run(SCHED_SJF, empty, 2, 0, w) == -1);
    CHECK(sched_run(SCHED_FCFS, good, 2, 0, w) == 0 && w[0] == 0 && w[1] == 0.5);
}

int main(void)
{
    RUN(test_sched_by_hand);
    RUN(test_sjf_is_least);
    RUN(test_srtf_is_least);
    RUN(test_round_robin_shares);
    RUN(test_sched_refuses);
    CHECK_DONE();
}
