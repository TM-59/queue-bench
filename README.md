# queue-bench

Computer and systems engineering in C11: queueing, caching, scheduling, congestion control and reliability, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it numerically.

## Models

### The M/M/1 queue and Little's law

A single server fed by Poisson arrivals with exponential service times keeps a customer for $W = 1 / (\mu - \lambda)$ on average and holds $L = \rho / (1 - \rho)$ customers, so the time in the system grows like $1 / (1 - \rho)$ as the load $\rho = \lambda / \mu$ approaches 1. Little's law $L = \lambda W$ ties the two together for any system. `mm1_simulate` simulates the queue event by event (Lindley's recursion for the departure times, xoshiro256\*\* for the random numbers) and measures the averages over a window after a warm-up; `mm1_theory` gives the closed forms. The tests compare them through 99.9 % confidence intervals over 20 replications with a fixed seed, all settings fixed before the model was written ([src/queue.c](src/queue.c), theory in [docs/theory/01-mm1-little.md](docs/theory/01-mm1-little.md)).

![Mean time in system of an M/M/1 queue](docs/theory/figures/mean-time.svg)

![Little's law, replication by replication](docs/theory/figures/little.svg)

What `make test` compares with theory (measured on the current code, μ = 1, 20 replications of 5 × 10⁵ time units each):

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Mean time in system at ρ = 0.5, 0.8, 0.9 | 1.995 ± 0.012, 4.981 ± 0.084, 9.899 ± 0.300 | 1 / (μ − λ) = 2, 5, 10 | theory inside the 99.9 % interval; half-width at most 5 % |
| Mean number in system at ρ = 0.5, 0.8, 0.9 | 0.998 ± 0.007, 3.985 ± 0.069, 8.910 ± 0.275 | ρ / (1 − ρ) = 1, 4, 9 | the same |
| Little residuals L − λW and Lq − λWq | means within 0.00002 of 0 with half-widths at most 0.00018; at most 2.1 × 10⁻⁴ of L in any replication | 0 | 0 inside the 99.9 % interval; half-width at most 1 % of L |
| Busy fraction of the server | 0.4998 ± 0.0013, 0.7998 ± 0.0017, 0.8999 ± 0.0017 | ρ | ρ inside the 99.9 % interval; half-width at most 1 % of ρ |
| Closed forms ρ, L, Lq, W, Wq | `mm1_theory` for four rate pairs | written out in the test | 10⁻¹² relative |
| Bad input | 17 of 17 refused, 2 of 2 good calls solved | refused | exact |

### The M/M/c queue and the Erlang C formula

One line for several servers: a customer finds all $c$ servers busy with the probability of the Erlang C formula, and those who have to wait then wait an exponential time of mean $1 / (c\mu - \lambda)$. `erlang_c` evaluates the formula without factorials, for any number of servers, and `mmc_simulate` measures the same quantities customer by customer ([src/erlang.c](src/erlang.c), theory in [docs/theory/02-mmc-erlang.md](docs/theory/02-mmc-erlang.md)). Over 20 replications the simulated fraction of customers that wait is 0.5537 ± 0.0027 with 5 servers at 80 % load (formula 0.5541) and 0.6685 ± 0.0044 with 10 servers at 90 % (formula 0.6687).

![Probability of waiting against the load per server](docs/theory/figures/erlang-c.svg)

### Hit rates of an LRU cache

A cache that throws out the least recently used item serves a fraction of the requests that depends on how unequal the popularities are. For a few items the hit rate is an exact sum over the contents of the cache; for many the Che approximation needs one characteristic time, the root of $\sum (1 - e^{-q_i t}) = C$. `lru_simulate` plays the requests through a real LRU list ([src/lru.c](src/lru.c), theory in [docs/theory/03-lru-che.md](docs/theory/03-lru-che.md)): its hit rates have the exact values of six small caches inside their 99.9 % intervals, and for 10000 items with Zipf popularity they are within 0.07 % of the approximation for capacities from 100 to 3000 (tolerance 2 %).

![Hit rate against the capacity](docs/theory/figures/lru-che.svg)

### CPU scheduling

The order in which jobs get the processor does not change the work but changes the wait. `sched_run` simulates first come first served, shortest job first, shortest remaining time first and round robin ([src/sched.c](src/sched.c), theory in [docs/theory/04-scheduling.md](docs/theory/04-scheduling.md)). For jobs that are ready together shortest job first is the best of all orders, checked against exhaustive search, and halves the mean wait of 50 jobs from 24.6 to 12.3 mean processor times, below first come first served and round robin on 1000 of 1000 random workloads. When jobs arrive over time the shortest remaining time is the best.

![Mean wait of four policies against the load](docs/theory/figures/sched-load.svg)

### TCP congestion control

A TCP sender adds one segment per round trip to its window and halves it at every loss. Its throughput then falls with the square root of the loss rate $p$: $1.22\, \mathrm{MSS} / (\mathrm{RTT} \sqrt p)$ when losses come at regular distances and $1.31\, \mathrm{MSS} / (\mathrm{RTT} \sqrt p)$ when they are random. `aimd_simulate` plays the window segment by segment ([src/aimd.c](src/aimd.c), theory in [docs/theory/05-aimd.md](docs/theory/05-aimd.md)) and is within 0.018 % of the first law at $p = 10^{-3}$ and below; the second lies inside the 99.9 % intervals of 20 replications.

![Throughput times the square root of the loss rate](docs/theory/figures/aimd-throughput.svg)

### Series and parallel reliability

A system that needs all of its independent components works with the product of their probabilities; one that needs a single component fails only with the product of the failure probabilities. Ten components of 0.9 in series work with 0.35, ten of 0.5 in parallel with 0.999. `reliability_k_of_n` covers everything in between ([src/reliability.c](src/reliability.c), theory in [docs/theory/06-reliability.md](docs/theory/06-reliability.md)); it agrees with the sum over all states, and a million simulated trials lie inside the 99.9 % interval for eight systems.

![Reliability over time](docs/theory/figures/reliability-time.svg)

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (a few seconds)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Computer and systems engineering: Weibull lifetimes and MTBF, Consistent hashing load balance, Amdahl's law.

## License

MIT, see [LICENSE](LICENSE).
