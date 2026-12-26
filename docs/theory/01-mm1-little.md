# 1. The M/M/1 queue and Little's law

A web server answering requests, a disk serving reads, a checkout with one cashier: each is a single server fed by a stream of customers who wait in line when it is busy. When the arrivals form a Poisson process and the service times are exponential, the queue is M/M/1, the one queueing model whose steady state can be written down in a line, and it already shows the central lesson of capacity planning: as the load $\rho$ approaches 1 the time in the system grows like $1 / (1 - \rho)$, so a server at 90 % load keeps customers ten times as long as their service takes. Little's law then turns any one of the averages into another. The model simulates the queue event by event and compares the measured averages with theory through confidence intervals over independent replications (see [the simulation settings](README.md#simulation-runs-and-confidence-intervals)). Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — M/M/1: W = 1/(μ − λ) and L = ρ/(1 − ρ)

**Statement.** Customers arrive as a Poisson process of rate $\lambda$ and are served one at a time, first come first served, by one server whose service times are independent and exponential with rate $\mu$. If $\rho = \lambda / \mu < 1$, the number in the system has the steady-state distribution

$$P(N = n) = (1 - \rho)\, \rho^n, \qquad n = 0, 1, 2, \dots,$$

so the mean number in the system and the mean number waiting are

$$L = \frac{\rho}{1 - \rho}, \qquad L_q = \frac{\rho^2}{1 - \rho},$$

and the mean time in the system and the mean wait before service are

$$W = \frac{1}{\mu - \lambda}, \qquad W_q = \frac{\rho}{\mu - \lambda}.$$

With $\mu = 1$: at $\rho = 0.5$, $W = 2$ and $L = 1$; at $\rho = 0.8$, $W = 5$ and $L = 4$; at $\rho = 0.9$, $W = 10$ and $L = 9$. If $\rho \ge 1$ the queue grows without bound and there is no steady state.

![Mean time in system against the load](figures/mean-time.svg)

*Figure: the mean time in system $W$ against the load $\rho$ with $\mu = 1$, from $1 / (\mu - \lambda)$ (line) and from `mm1_simulate` (dots, the mean over 20 replications of the settings in the handbook, with the ends of the 99.9 % interval as lighter dots).*

**Assumptions and where they break.** Poisson arrivals (independent customers, no batches, a rate that does not change in time), exponential service times independent of the arrivals, one server, an unlimited waiting room, no customer leaving the line, and the steady state, reached only after the start-up transient has died out. Real service times are rarely exponential: with a general service time the M/G/1 queue has $W_q = \lambda\, E[S^2] / (2 (1 - \rho))$ (Pollaczek–Khinchine), which equals the M/M/1 value only when the squared coefficient of variation of the service time is 1. Near $\rho = 1$ the steady state is reached ever more slowly, about $1 / (\mu (1 - \sqrt\rho)^2)$ time units, and the averages of a finite run scatter widely; that is why the checks stop at $\rho = 0.9$ and use long runs.

**Derivation outline.** The number in the system is a birth–death process with birth rate $\lambda$ and death rate $\mu$ in every state $n \ge 1$. In the steady state the flow across the cut between states $n$ and $n + 1$ balances, $\lambda\, p_n = \mu\, p_{n+1}$, so $p_n = \rho^n p_0$, and $\sum_n p_n = 1$ gives $p_0 = 1 - \rho$. Then $L = \sum_n n\, p_n = \rho / (1 - \rho)$ and $L_q = \sum_{n \ge 1} (n - 1)\, p_n = \rho^2 / (1 - \rho)$. By the PASTA property an arriving customer finds $n$ customers with probability $p_n$ and, by the memorylessness of the service, waits for $n$ full services, so $W = E[N + 1] / \mu = 1 / (\mu - \lambda)$ and $W_q = W - 1 / \mu = \rho / (\mu - \lambda)$. See Kleinrock, *Queueing Systems, Volume 1: Theory*, section 3.2, and Harchol-Balter, *Performance Modeling and Design of Computer Systems*, chapter 13.

**Code.** `mm1_theory` in `src/queue.c` returns $\rho$, $L$, $L_q$, $W$ and $W_q$ from $\lambda$ and $\mu$. `mm1_simulate` simulates the queue event by event: exponential inter-arrival times; a customer's service time is drawn when it arrives and its departure time follows from Lindley's recursion, $D_n = \max(A_n, D_{n-1}) + S_n$, which is exact for one server and first come first served; departures waiting to happen are held in order in a ring buffer. After the warm-up it integrates $N(t)$ and the number waiting over the window, counts the arrivals in the window and averages their time in the system and their wait.

**Check.** `test_mm1_theory`: `mm1_theory` agrees with the closed forms written out in the test to 10⁻¹² relative for four pairs $(\lambda, \mu)$. `test_mm1_mean_time`: for $\rho = 0.5, 0.8, 0.9$, $1 / (\mu - \lambda)$ lies inside the 99.9 % interval of the simulated $W$ over 20 replications and $\rho / (1 - \rho)$ inside that of the time-average $L$, each interval with a half-width at most 5 % of the theoretical value; all 20 replications run with finite outputs and enough arrivals. Measured: $W$ = 1.995431 ± 0.011972, 4.980931 ± 0.083892 and 9.898683 ± 0.300351 against 2, 5 and 10, and $L$ = 0.997784 ± 0.006832, 3.984669 ± 0.068537 and 8.909874 ± 0.274695 against 1, 4 and 9; the widest interval is ±3.0 % of $W$ at $\rho = 0.9$, close to the 2.7 % predicted from the asymptotic variance. Over $\rho = 0.1, \dots, 0.9$ in the figure every mean lies within its interval of $1 / (\mu - \lambda)$.

## S02 — Little's law: L = λW

**Statement.** For any system that customers enter and leave, if the long-run arrival rate $\lambda$ and the long-run mean time in the system $W$ exist and are finite, then the long-run time-average number in the system is

$$L = \lambda W.$$

The law needs no assumption on the arrival process, the service times, the number of servers or the order of service. Applied to the waiting line alone it gives $L_q = \lambda W_q$; applied to the server alone, where each customer stays for its service time of mean $1 / \mu$ and there is at most one customer, it gives the fraction of time the server is busy, $\lambda / \mu = \rho$.

![Time-average number in system against arrival rate times mean time in system](figures/little.svg)

*Figure: for each replication at $\rho = 0.5, 0.8, 0.9$, the time-average number in system $L$ measured over the window against the measured arrival rate times the measured mean time in system, $\hat\lambda W$ (dots), with the line $L = \lambda W$.*

**Assumptions and where they break.** The limits exist: the system is stable, so that it does not accumulate customers for ever, and the averages converge. On a finite window the law holds up to boundary terms: customers already present when the window opens, and customers still present when it closes, are counted in the time average but not, or only in part, in the mean time in system. These terms are bounded by a few busy periods, so their effect on $L$ shrinks like the inverse of the window length; their expectation is zero in the steady state, which is why the residual $L - \hat\lambda W$ is tested against 0 with a confidence interval rather than required to vanish.

**Derivation outline.** Draw $N(t)$ over $[0, T]$ and compute the area under it in two ways: along time it is $\int_0^T N(t)\, dt = T \cdot \overline{N}_T$, and customer by customer it is the sum of the times the customers spend in the system, $\sum_k W_k$, up to the boundary terms. Dividing by $T$ and writing the sum as the number of arrivals $A(T)$ times their mean time, $\overline{N}_T \approx (A(T) / T) \cdot (\sum_k W_k / A(T))$; as $T \to \infty$ the boundary terms vanish relative to $T$, which gives $L = \lambda W$. See Little, *A proof for the queuing formula L = λW*, Operations Research 9 (1961), and Stidham, *A last word on L = λW*, Operations Research 22 (1974).

**Code.** `mm1_simulate` in `src/queue.c`, as in S01; it returns the measured arrival rate (arrivals in the window over its length), the time averages $L$ and $L_q$ and the busy fraction over the window, and the mean time in system and mean wait of the customers who arrive in the window. It returns $-1$ for a rate that is not a positive finite number, $\lambda \ge \mu$, a warm-up that is negative or not finite, a window that is not a positive finite number, or no place for the result. `mm1_theory` returns $-1$ for the same rates.

**Check.** `test_little_law`: for $\rho = 0.5, 0.8, 0.9$ and 20 replications each, 0 lies inside the 99.9 % interval of the residual $L - \hat\lambda W$ and inside that of $L_q - \hat\lambda W_q$, and $\rho$ inside that of the busy fraction, each interval with a half-width at most 1 % of $L$ (for the residuals) or of $\rho$ (for the busy fraction); all 20 replications run with finite outputs and enough arrivals. Measured: $L - \hat\lambda W$ = −0.0000023 ± 0.0000070, 0.0000167 ± 0.0001792 and −0.0000006 ± 0.0001700 for $\rho = 0.5, 0.8, 0.9$, at most $2.1 \times 10^{-4}$ of $L$ in any single replication, so the boundary terms of a window of $5 \times 10^5$ time units are tiny; the busy fraction is 0.499812 ± 0.001256, 0.799798 ± 0.001691 and 0.899933 ± 0.001739. 17 of 17 bad calls are refused with 2 of 2 good calls solved. `test_rejects_bad_input`: the bad calls are refused while a good run is solved.
