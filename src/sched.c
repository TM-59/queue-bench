/* CPU scheduling policies on one processor, simulated from event to event. */
#include "sched.h"

#include <math.h>
#include <stdlib.h>

/* A job on its way through the processor. */
typedef struct {
    double arrival, burst, left;
    int index;
} Task;

static int by_arrival(const void *a, const void *b)
{
    const Task *x = a, *y = b;
    if (x->arrival != y->arrival) {
        return x->arrival > y->arrival ? 1 : -1;
    }
    return (x->index > y->index) - (x->index < y->index);
}

static int good_jobs(Policy policy, const Job *jobs, int n, double quantum)
{
    if (!jobs || n < 1 || (int)policy < SCHED_FCFS || (int)policy > SCHED_RR ||
        (policy == SCHED_RR && (!(quantum > 0) || !isfinite(quantum)))) {
        return 0;
    }
    for (int i = 0; i < n; i++) {
        if (!(jobs[i].arrival >= 0) || !isfinite(jobs[i].arrival) || !(jobs[i].burst > 0) ||
            !isfinite(jobs[i].burst)) {
            return 0;
        }
    }
    return 1;
}

/* The position in the line of the task to run: the first one, or the one with the least time left.
 * Tasks run to completion under SJF, where the time left of a waiting task is its whole burst. */
static int choose(Policy policy, const Task *task, const int *line, int count)
{
    int best = 0;
    if (policy == SCHED_SJF || policy == SCHED_SRTF) {
        for (int i = 1; i < count; i++) {
            const Task *a = &task[line[i]], *b = &task[line[best]];
            if (a->left < b->left || (a->left == b->left && a->index < b->index)) {
                best = i;
            }
        }
    }
    return best;
}

int sched_run(Policy policy, const Job *jobs, int n, double quantum, double *wait)
{
    if (!wait || !good_jobs(policy, jobs, n, quantum)) {
        return -1;
    }
    Task *task = malloc((size_t)n * sizeof *task);
    int *line = malloc((size_t)n * sizeof *line); /* the ready tasks, in the order they joined */
    if (!task || !line) {
        free(task);
        free(line);
        return -1;
    }
    for (int i = 0; i < n; i++) {
        task[i] = (Task){jobs[i].arrival, jobs[i].burst, jobs[i].burst, i};
    }
    qsort(task, (size_t)n, sizeof *task, by_arrival);
    double now = 0;
    int count = 0, next = 0;
    while (count > 0 || next < n) {
        if (count == 0 && task[next].arrival > now) {
            now = task[next].arrival;
        }
        while (next < n && task[next].arrival <= now) {
            line[count++] = next++;
        }
        int at = choose(policy, task, line, count), k = line[at];
        for (int i = at; i + 1 < count; i++) { /* out of the line while it runs */
            line[i] = line[i + 1];
        }
        count--;
        double slice = task[k].left;
        if (policy == SCHED_RR && quantum < slice) {
            slice = quantum;
        }
        if (policy == SCHED_SRTF && next < n && task[next].arrival - now < slice) {
            slice = task[next].arrival - now;
        }
        int ends = slice == task[k].left;
        now += slice;
        task[k].left -= slice;
        if (ends) {
            double w = now - task[k].arrival - task[k].burst;
            wait[task[k].index] = w > 0 ? w : 0; /* no negative rounding error */
        } else {
            while (next < n && task[next].arrival <= now) {
                line[count++] = next++;
            }
            line[count++] = k;
        }
    }
    free(task);
    free(line);
    return 0;
}
