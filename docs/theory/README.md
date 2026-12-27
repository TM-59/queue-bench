# Theory handbook

Why the models are correct, from the repository alone: every law and formula the code relies on, each stated in Markdown **with a figure**, its assumptions, a derivation outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: time is measured in units of the mean service time, so the service rate is $\mu = 1$ unless stated otherwise; $\lambda$ is the arrival rate and $\rho = \lambda / \mu$ the load. $N(t)$ is the number of customers in the system (waiting or in service) at time $t$, $L$ its long-run time average and $L_q$ that of the number waiting; $W$ is the mean time a customer spends in the system and $W_q$ the mean time it waits before service starts.
- The reference values are the closed forms of queueing theory, written out in the tests independently of `src/queue.c`.
- The model is a simulation driven by pseudo-random numbers, so it is compared with theory through confidence intervals over independent replications with a fixed seed; the seed, the run lengths and the interval are fixed below, before the model was written, and are not tuned afterwards.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a legend covers data, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [The M/M/1 queue and Little's law](01-mm1-little.md) — the mean time in system and the mean number in system of a single-server queue, and the law that ties them together
2. [The M/M/c queue and the Erlang C formula](02-mmc-erlang.md) — the probability that a customer has to wait for one of several servers, and how long the wait then is
3. [Hit rates of an LRU cache](03-lru-che.md) — the exact hit rate for a few items, and the Che approximation for many
4. [CPU scheduling](04-scheduling.md) — why the shortest job goes first, and what preemption and round robin change
5. [TCP congestion control](05-aimd.md) — how additive increase and multiplicative decrease tie the throughput to the square root of the loss rate
6. [Series and parallel reliability](06-reliability.md) — systems that need all, one or some of their components, and how long they live

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 M/M/1: W = 1/(mu - lambda), L = rho/(1 - rho)"] --> S02["S02 Little's law: L = lambda W, Lq = lambda Wq, busy fraction = rho"]
    S01 --> S03["S03 Erlang C: the probability of waiting for one of c servers"]
    S02 --> S03
    S03 --> S04["S04 the wait of those who wait is exponential, rate c mu - lambda"]
    S05["S05 LRU under independent requests: exact hit rate as a sum over the contents"] --> S06["S06 Che approximation: one characteristic time for all items"]
    S01 --> S08
    S07["S07 shortest job first: least mean wait of jobs ready together"] --> S08["S08 arrivals: shortest remaining time is least; round robin shares equally"]
    S09["S09 periodic losses: 1.22 MSS / (RTT sqrt p)"] --> S10["S10 random losses: 1.31 MSS / (RTT sqrt p)"]
    S11["S11 series: product of p; parallel: 1 - product of (1 - p)"] --> S12["S12 at least k of n; mean lifetime sum 1 / j"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | In an M/M/1 queue with $\lambda < \mu$, the number in system in the steady state is geometric, $P(N = n) = (1 - \rho) \rho^n$, so $L = \rho / (1 - \rho)$ and $L_q = \rho^2 / (1 - \rho)$, and the mean time in system is $W = 1 / (\mu - \lambda)$ with mean wait $W_q = \rho / (\mu - \lambda)$ | [1](01-mm1-little.md) | `figures/mean-time.svg` | `src/queue.c#mm1_theory`, `src/queue.c#mm1_simulate` | `tests/test_queue.c#test_mm1_theory`, `tests/test_queue.c#test_mm1_mean_time` |
| S02 | Little's law: in any queueing system in the steady state, the mean number in the system equals the arrival rate times the mean time spent in it, $L = \lambda W$; applied to the waiting line it gives $L_q = \lambda W_q$, and applied to the server alone it gives a busy fraction of $\lambda / \mu = \rho$ | [1](01-mm1-little.md) | `figures/little.svg` | `src/queue.c#mm1_simulate` | `tests/test_queue.c#test_little_law`, `tests/test_queue.c#test_rejects_bad_input` |
| S03 | In an M/M/c queue with $a = \lambda / \mu$ and $\rho = a / c < 1$ a customer waits with probability $C(c, a) = \frac{a^c / c!}{(1 - \rho) \sum_{n < c} a^n / n! + a^c / c!}$; the mean wait is $C / (c\mu - \lambda)$ | [2](02-mmc-erlang.md) | `figures/erlang-c.svg` | `src/erlang.c#erlang_c`, `src/erlang.c#mmc_theory`, `src/erlang.c#mmc_simulate` | `tests/test_erlang.c#test_erlang_c`, `tests/test_erlang.c#test_mmc_theory`, `tests/test_erlang.c#test_mmc_simulation` |
| S04 | The wait exceeds $t$ with probability $C(c, a)\, e^{-(c\mu - \lambda) t}$ | [2](02-mmc-erlang.md) | `figures/wait-tail.svg` | `src/erlang.c#mmc_wait_tail`, `src/erlang.c#mmc_simulate` | `tests/test_erlang.c#test_wait_tail`, `tests/test_erlang.c#test_mmc_simulation` |
| S05 | Under independent requests an LRU cache holds $i_1, \dots, i_C$ in this order of last use with probability $\prod_k q_{i_k} / (1 - q_{i_1} - \dots - q_{i_{k-1}})$, and the hit rate is the mean of $q_{i_1} + \dots + q_{i_C}$ | [3](03-lru-che.md) | `figures/lru-small.svg` | `src/lru.c#lru_simulate`, `src/lru.c#zipf_popularity` | `tests/test_lru.c#test_lru_exact`, `tests/test_lru.c#test_zipf_popularity` |
| S06 | With $t_C$ from $\sum (1 - e^{-q_i t_C}) = C$ the hit rate is close to $\sum q_i (1 - e^{-q_i t_C})$ | [3](03-lru-che.md) | `figures/lru-che.svg` | `src/lru.c#che_time`, `src/lru.c#che_hit_rate`, `src/lru.c#lru_simulate` | `tests/test_lru.c#test_che_time`, `tests/test_lru.c#test_che_hit_rate` |
| S07 | For jobs ready together, increasing order of processor time gives the least mean wait, $\frac{1}{n} \sum_k (n - k)\, p_{(k)}$ | [4](04-scheduling.md) | `figures/sched-batch.svg` | `src/sched.c#sched_run` | `tests/test_sched.c#test_sched_by_hand`, `tests/test_sched.c#test_sjf_is_least` |
| S08 | With arrivals the shortest remaining time gives the least mean wait; round robin with quantum $q$ ends job $k$ at $\sum_j \min(p_j, p_k)$ up to $(n - 1) q$ | [4](04-scheduling.md) | `figures/sched-load.svg` | `src/sched.c#sched_run` | `tests/test_sched.c#test_srtf_is_least`, `tests/test_sched.c#test_round_robin_shares` |
| S09 | With every $(1/p)$-th segment lost, AIMD carries $\sqrt{3/2}\, \mathrm{MSS} / (\mathrm{RTT} \sqrt p)$ | [5](05-aimd.md) | `figures/aimd-window.svg` | `src/aimd.c#aimd_periodic`, `src/aimd.c#aimd_simulate` | `tests/test_aimd.c#test_aimd_periodic` |
| S10 | With independent random losses the constant is $1.3098\dots$ | [5](05-aimd.md) | `figures/aimd-throughput.svg` | `src/aimd.c#aimd_random`, `src/aimd.c#aimd_simulate` | `tests/test_aimd.c#test_aimd_random` |
| S11 | Independent components work with $\prod p_i$ in series and $1 - \prod (1 - p_i)$ in parallel | [6](06-reliability.md) | `figures/reliability-size.svg` | `src/reliability.c#reliability_series`, `src/reliability.c#reliability_parallel`, `src/reliability.c#reliability_simulate` | `tests/test_reliability.c#test_series_parallel`, `tests/test_reliability.c#test_reliability_monte_carlo` |
| S12 | At least $k$ of $n$ by the recurrence over the components; with exponential lifetimes of mean 1 the system lives $\sum_{j=k}^{n} 1/j$ on average | [6](06-reliability.md) | `figures/reliability-time.svg` | `src/reliability.c#reliability_k_of_n` | `tests/test_reliability.c#test_k_of_n`, `tests/test_reliability.c#test_mean_lifetime` |

## Simulation runs and confidence intervals

These settings were fixed and committed before the model was written. They are not changed to make a check pass; a failing check with these settings is a finding about the model.

- **Pseudo-random numbers.** xoshiro256\*\* (Blackman and Vigna), its state filled from the 64-bit seed by splitmix64. A uniform number is $u = (\lfloor x / 2^{11} \rfloor + 0.5) / 2^{53}$ for the 64-bit output $x$, so $0 < u < 1$; an exponential time with rate $r$ is $-\ln(u) / r$.
- **Seed.** Replication $i = 0, 1, \dots, 19$ is run with seed `20261226 + i`. A fixed seed makes every run of `make test` give the same numbers, so a pass or a failure can be reproduced exactly.
- **Run length.** Each replication starts empty, runs a warm-up of 10⁴ time units that is discarded, then measures over a window of $5 \times 10^5$ time units. The slowest load checked, $\rho = 0.9$, has a relaxation time of $1 / (\mu (1 - \sqrt{\rho})^2) \approx 380$ time units (Morse), so the warm-up is about 26 relaxation times and the bias left from the empty start is far below the statistical error.
- **Loads.** $\rho = 0.5, 0.8$ and $0.9$ with $\mu = 1$; each has 20 replications.
- **Confidence interval.** For an estimate with replication values $x_1, \dots, x_R$ ($R = 20$), mean $\bar{x}$ and sample standard deviation $s$, the 99.9 % interval is $\bar{x} \pm h$ with $h = t\, s / \sqrt{R}$ and $t = t_{0.9995, 19} = 3.883$ (Student's t; the replications are independent, and each replication average over a long window is close to normal). A check passes when the theoretical value lies inside the interval.
- **Why 99.9 %.** There are 15 interval checks (five per load, below). If the model is right, each fails with probability 0.001, so the chance that a correct model fails any of them is at most 1.5 % (the union bound). A 95 % interval would fail a correct model in more than half of the runs of such a family.
- **Precision bounds.** An interval that is too wide would let a poor model pass, so every check also asks for a narrow interval: $h$ at most 5 % of the theoretical $W$ or $L$, at most 1 % of $L$ for the Little residuals and at most 1 % of $\rho$ for the busy fraction. The asymptotic variance of the time-average number in an M/M/1 system, $2 \rho (1 + 4\rho - 4\rho^2 + \rho^3) / (\mu (1 - \rho)^4)$ per unit time (Whitt, *Planning queueing simulations*, Management Science 35, 1989), predicts a half-width of about 0.7 %, 1.4 % and 2.7 % of $L$ for $\rho = 0.5, 0.8, 0.9$ with these run lengths, so the 5 % bound leaves room while still rejecting a run that is far too short or far too noisy.
- **Counts.** Every check needs all 20 replications of its load to have run, with finite outputs, and each replication to have counted at least $0.9 \lambda \times 5 \times 10^5$ arrivals in its window (the expected count is $\lambda \times 5 \times 10^5$, with a standard deviation below 0.3 % of it).

## Checks and tolerances

Every simulation starts from outputs filled with NaN, a value that is not a number counts as a failure, and the largest error over a set of values keeps a NaN.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_mm1_theory` | `mm1_theory` against $\rho = \lambda / \mu$, $L = \rho / (1 - \rho)$, $L_q = \rho^2 / (1 - \rho)$, $W = 1 / (\mu - \lambda)$ and $W_q = \rho / (\mu - \lambda)$ written out in the test, for $(\lambda, \mu) = (0.5, 1), (0.8, 1), (0.9, 1), (3, 4)$ | 10⁻¹² relative |
| `test_mm1_mean_time` | for $\rho = 0.5, 0.8, 0.9$: the mean over 20 replications of the simulated $W$ and of the time-average $L$ against $1 / (\mu - \lambda)$ and $\rho / (1 - \rho)$; all 20 replications run, each with enough arrivals | theory inside the 99.9 % interval; $h \le$ 5 % of theory |
| `test_little_law` | for $\rho = 0.5, 0.8, 0.9$: the replication residuals $L - \hat\lambda W$ and $L_q - \hat\lambda W_q$, with $\hat\lambda$ the measured arrival rate, against 0, and the busy fraction against $\rho$; all 20 replications run, each with enough arrivals | 0 or $\rho$ inside the 99.9 % interval; $h \le$ 1 % of $L$ or of $\rho$ |
| `test_rejects_bad_input` | `mm1_theory` and `mm1_simulate` with $\lambda \le 0$, $\mu \le 0$, $\lambda \ge \mu$, a NaN rate, a negative warm-up and a zero window return $-1$, while a good run is solved | exact |
| `test_erlang_c` | 1900 pairs of $c \le 100$ and $\rho$: `erlang_c` against the formula summed term by term; $C(1, a)$ against $a$; ten values of Table 5.1 of Adan and Resing | 10⁻¹² relative; 10⁻¹⁵; the two decimals printed there |
| `test_mmc_theory` | four queues with $\mu = 2.5$: $\rho$, $C$, $L_q$, $W_q$, $L$, $W$ against the closed forms | 10⁻¹² relative |
| `test_mmc_simulation` | $(c, \rho) = (1, 0.8), (2, 0.7), (5, 0.8), (10, 0.9)$, 20 replications of 500000 customers after 50000 discarded ones, seeds `20261227 + i`: the fraction that waits, the mean wait and the fraction that waits longer than $1 / (c\mu - \lambda)$ | theory inside the 99.9 % interval; $h \le$ 3 %, 8 %, 8 % of theory |
| `test_wait_tail` | the four queues: the tail at four times against the formula; its integral against $W_q$ | 10⁻¹², 10⁻⁹ relative |
| `test_erlang_refuses` | loads at or above capacity, no servers, negative times and counts, no place for the result | exact |
| `test_zipf_popularity` | 10000 popularities of exponent 0.8: their sum against 1, their ratios against the power law | 10⁻¹² relative |
| `test_lru_exact` | six caches of 2 to 8 items, 20 replications of 600000 requests after 100000 discarded ones, seeds `20261227 + i`: the hit rate against the sum over all contents | exact value inside the 99.9 % interval; $h \le$ 0.5 % |
| `test_che_time` | 10000 items, exponents 0, 0.6, 1.2, capacities 1, 100, 1000, 9000: the equation of $t_C$, the sum of the hit rate, and $C / n$ for equal popularities | 10⁻⁹ relative |
| `test_che_hit_rate` | 10000 items, exponents 0.8 and 1.2, capacities 100, 300, 1000, 3000: the mean hit rate of 20 replications against the approximation | 2 %; $h \le$ 0.5 % of the mean |
| `test_lru_refuses` | capacities that are not between 1 and $n - 1$, popularities that are not positive, bad counts and exponents | exact |
| `test_sched_by_hand` | five schedules of three jobs worked out by hand | exact |
| `test_sjf_is_least` | 200 workloads of 7 jobs: shortest job first against the least of all orders; 1000 workloads of 50 jobs: against the closed form, and below first come first served and round robin on each | 10⁻¹² relative; every workload |
| `test_srtf_is_least` | 2000 workloads of 50 jobs arriving at 80 % load: shortest remaining time not above the other three on each; shortest job first below first come first served and round robin on average | 10⁻¹² |
| `test_round_robin_shares` | quanta 0.1, 0.01, 0.001, 100 workloads of 50 jobs: completion times against $\sum_j \min(p_j, p_k)$ | $(n - 1)\, q$ |
| `test_sched_refuses` | no jobs, negative arrivals, empty bursts, no quantum, an unknown policy | exact |
| `test_aimd_periodic` | the law against $1/p$ segments in $W/2$ round trips; the simulated sawtooth against the law for $p = 10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}$; the constant against 1.22 | 10⁻¹² relative; 5 % at $10^{-2}$, 1 % below; rounding |
| `test_aimd_random` | the constant against a numerical integral and 1.31; 20 replications at $p = 10^{-3}$ and $10^{-4}$ against the law | 10⁻¹⁰ relative; rounding; 99.9 % interval, half-width at most 1.5 % and 3 % |
| `test_aimd_refuses` | loss rates outside $(0, 1)$ and no losses return NaN | exact |
| `test_series_parallel` | 200 random systems of 1 to 10 components against the sum over all $2^n$ states | 10⁻¹² |
| `test_k_of_n` | the same for every $k$; $k = n$ and $k = 1$ against series and parallel; 2 of 3 with $p = 0.9$ | 10⁻¹²; 10⁻¹⁴ relative |
| `test_reliability_monte_carlo` | eight systems, 10⁶ trials each: the working fraction against the sum over the states | 99.9 % interval, half-width at most 0.002 |
| `test_mean_lifetime` | four systems of exponential components: the integral of the reliability over time against $\sum_{j=k}^{n} 1/j$ | 10⁻⁹ relative |
| `test_reliability_refuses` | probabilities outside $[0, 1]$, no components, impossible $k$, no trials | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
| `src/rng.c#rng_seed` | fills the state of the random number generator from a seed |
| `src/rng.c#rng_uniform` | the next uniform number in (0, 1) |
| `src/rng.c#rng_exponential` | the next exponential time |
