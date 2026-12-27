/* CPU scheduling: a stub until the checks of tests/test_sched.c are in place. */
#include "sched.h"

int sched_run(Policy policy, const Job *jobs, int n, double quantum, double *wait)
{
    (void)policy;
    (void)jobs;
    (void)n;
    (void)quantum;
    (void)wait;
    return -1;
}
