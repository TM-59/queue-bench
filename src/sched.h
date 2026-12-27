/* CPU scheduling policies on one processor (docs/theory/04-scheduling.md). */
#ifndef SCHED_H
#define SCHED_H

typedef struct {
    double arrival; /* when the job becomes ready, >= 0 */
    double burst;   /* processor time it needs, > 0 */
} Job;

typedef enum {
    SCHED_FCFS, /* first come first served, to completion */
    SCHED_SJF,  /* shortest job first among those ready, to completion */
    SCHED_SRTF, /* shortest remaining time first; an arriving job may take over */
    SCHED_RR    /* round robin: at most quantum at a time, then to the end of the line */
} Policy;

/* Run n jobs under a policy and store in wait[i] the time job i spends ready but not running, that
 * is, completion - arrival - burst. Ties go to the lower index; under round robin a job arriving
 * exactly when a quantum ends joins the line before the job that ran. quantum is used by round robin
 * only. Returns 0, or -1 for bad input or when memory runs out. */
int sched_run(Policy policy, const Job *jobs, int n, double quantum, double *wait);

#endif
