# 4. CPU scheduling

Several jobs want one processor. The order in which they get it does not change the work, but it changes how long they wait: a long job at the front keeps everyone behind it waiting. The measured numbers quoted here are printed by `make test` or taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S07 — Shortest job first minimises the mean wait

**Statement.** Let $n$ jobs with processor times $p_1, \dots, p_n$ be ready at the same time. Running them to completion in the order of increasing time gives the least mean wait of all schedules, preemptive ones included:

$$\bar W_{\min} = \frac{1}{n} \sum_{k=1}^{n} (n - k)\, p_{(k)}, \qquad p_{(1)} \le \dots \le p_{(n)}.$$

![Mean wait of three policies against the number of jobs](figures/sched-batch.svg)

*Figure: mean wait of $n$ jobs that are ready together, with exponential times of mean 1, averaged over 400 workloads: `sched_run` for shortest job first and first come first served (dots) with their expected values $(n - 1)/4$ and $(n - 1)/2$ (lines), and for round robin with quantum 0.1 (green line), which waits as long as first come first served.*

**Assumptions and where they break.** One processor, times known in advance, switching costs nothing. Real schedulers do not know the times and have to guess them from the past; round robin needs no such knowledge and answers every job soon, which the mean wait does not show.

**Derivation outline.** Take any order run to completion in which a longer job comes directly before a shorter one, and exchange the two. The shorter one now waits less by the time of the longer one, the longer one more by the time of the shorter one, and no other job is affected: the sum falls. Only the increasing order allows no such exchange. In it job $(k)$ is waited for by the $n - k$ jobs after it. Interrupting a job helps nobody when no new job arrives. For exponential times of mean 1 the expected $k$-th smallest is $\sum_{j \le k} 1/(n - j + 1)$, and the sum becomes $(n - 1)/4$; in random order each job waits for half of the others, $(n - 1)/2$. Arpaci-Dusseau, *Operating Systems: Three Easy Pieces*, chapter 7 (Scheduling: Introduction), describes the policies and states the optimality without proof.

**Code.** `sched_run` in `src/sched.c` simulates the four policies from one event (an arrival, a completion, the end of a quantum) to the next.

**Check.** `test_sched_by_hand`: five schedules of three jobs worked out by hand, exactly. `test_sjf_is_least`: on 200 workloads of 7 jobs the mean wait is the least over all 5040 orders, and on 1000 workloads of 50 jobs it has the closed form, both to $1 \times 10^{-12}$ relative; it lies below first come first served and round robin on every one of the 1000. `test_sched_refuses`: bad input is refused. Measured: within $9 \times 10^{-16}$; mean waits 12.288, 24.584 and 24.568 for 50 jobs.

## S08 — With arrivals, the shortest remaining time; and what round robin does

**Statement.** When jobs arrive over time, running at every moment the job with the least remaining time gives the least mean wait of all schedules. Shortest job first without preemption is no longer optimal, but on average still below first come first served and round robin.

Round robin with a small quantum $q$ divides the processor equally among the jobs present. For jobs ready together, job $k$ then ends at

$$C_k = \sum_{j=1}^{n} \min(p_j, p_k), \quad \text{up to } (n - 1)\, q.$$

![Mean wait of four policies against the load](figures/sched-load.svg)

*Figure: mean wait against the load for jobs with exponential times of mean 1 that arrive at random, 100 workloads of 2000 jobs each: `sched_run` for three policies (dots) and for round robin with quantum 0.1 (green line, on the dots of first come first served), and the M/M/1 wait $\rho / (1 - \rho)$ (grey line), which first come first served and equal sharing both have.*

**Assumptions and where they break.** Those of S07. Preferring short jobs can starve long ones when the load is high.

**Derivation outline.** Suppose a schedule runs job $a$ while job $b$ with less remaining time is present. Collect all the later time the two get and give it first to $b$, then to $a$: the earlier of their two completions moves forward, the later one stays, and nobody else is affected. So a schedule that always runs the least remaining time cannot be improved. For round robin, when job $k$ has received $p_k$, every other job has received the same up to one quantum, or its whole time if that is less. Arpaci-Dusseau, chapter 7, calls the policy shortest time-to-completion first.

**Code.** `sched_run` with `SCHED_SRTF` and `SCHED_RR`.

**Check.** `test_srtf_is_least`: on 2000 workloads of 50 jobs arriving at 80 % load the shortest remaining time is never above another policy, and shortest job first is on average below first come first served and round robin. `test_round_robin_shares`: for quanta 0.1, 0.01 and 0.001 all completions of 100 workloads of 50 jobs are within $(n - 1)\,q$ of the sum above. Measured: mean waits 0.954 (shortest remaining time), 1.395 (shortest job), 2.496 (round robin) and 2.499 (first come); completions within 4.42, 0.470 and 0.0479 where 4.9, 0.49 and 0.049 are allowed.
