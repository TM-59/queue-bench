# 6. Series and parallel reliability

A chain breaks at its weakest link, and a second pump keeps the water running when the first one fails. How likely a system is to work follows from how likely its parts are and from how many of them it needs. The measured numbers quoted here are printed by `make test` or taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S11 — Series and parallel systems

**Statement.** Let component $i$ of $n$ work with probability $p_i$, independently of the others. A series system, which needs all of them, and a parallel system, which needs one, work with the probabilities

$$R_{\text{series}} = \prod_{i=1}^{n} p_i, \qquad R_{\text{parallel}} = 1 - \prod_{i=1}^{n} (1 - p_i).$$

![Reliability against the number of components](figures/reliability-size.svg)

*Figure: reliability against the number of equal components with $p = 0.9$ in series and $p = 0.5$ in parallel: the formulas (lines) and `reliability_simulate` with 100000 trials (dots).*

**Assumptions and where they break.** The components fail independently and only work or fail. A common cause, such as a power cut that stops both pumps, makes a redundant system far less reliable than the formula says.

**Derivation outline.** Independent events happen together with the product of their probabilities: all work with $\prod p_i$, all fail with $\prod (1 - p_i)$, and a parallel system fails only when all do. The NIST/SEMATECH *e-Handbook of Statistical Methods*, sections 8.1.8.2 (series model) and 8.1.8.3 (parallel or redundant model), states both for components with lifetimes: reliabilities multiply in series, failure probabilities in parallel.

**Code.** `reliability_series` and `reliability_parallel` in `src/reliability.c`; `reliability_simulate` draws the state of every component.

**Check.** `test_series_parallel`: for 200 random systems of 1 to 10 components both agree with the sum over all $2^n$ states to $1 \times 10^{-12}$. `test_reliability_monte_carlo`: for eight systems, five of them series or parallel, the working fraction of $10^6$ trials lies within the 99.9 % interval $\pm 3.291 \sqrt{R(1 - R) / 10^6}$ of that sum. `test_reliability_refuses`: bad input is refused. Measured: within $2 \times 10^{-15}$ of the sum over the states, and all eight fractions inside their intervals.

## S12 — At least k of n

**Statement.** Let $Q_j(m)$ be the probability that exactly $m$ of the first $j$ components work. Then $Q_0(0) = 1$ and

$$Q_j(m) = p_j\, Q_{j-1}(m - 1) + (1 - p_j)\, Q_{j-1}(m), \qquad R_{k/n} = \sum_{m=k}^{n} Q_n(m).$$

If all components have exponential lifetimes with the failure rate $\lambda$, the system works for a mean time of

$$T_{k/n} = \frac{1}{\lambda} \sum_{j=k}^{n} \frac{1}{j}.$$

![Reliability over time](figures/reliability-time.svg)

*Figure: probability of still working against time in mean component lifetimes: one component, three in series, three in parallel and two of three (`reliability_k_of_n` with $p = e^{-t}$). Two of three is better than one component only until $t = \ln 2$.*

**Assumptions and where they break.** Those of S11; for the mean time also a constant failure rate, that is, components that do not age, and no repair.

**Derivation outline.** The recurrence splits by the state of component $j$. For the mean time, consider the moments of failure: while $j$ components work, the next failure comes after a mean time $1 / (j\lambda)$, because the smallest of $j$ exponential times has the rate $j\lambda$. The system passes through $j = n, n - 1, \dots, k$. Series systems ($k = n$) live $1 / (n\lambda)$, parallel ones ($k = 1$) $H_n / \lambda$: the tenth redundant component adds only a tenth of a lifetime. For three equal components $R_{2/3} = 3p^2 - 2p^3$, which exceeds $p$ exactly when $p > 1/2$.

**Code.** `reliability_k_of_n` in `src/reliability.c`.

**Check.** `test_k_of_n`: for 200 random systems and every $k$ the recurrence agrees with the sum over all states, and at $k = n$ and $k = 1$ with S11, to $1 \times 10^{-12}$; two of three with $p = 0.9$ is $0.972$. `test_reliability_monte_carlo`: the three systems 2 of 3, 3 of 5 and 5 of 8 as in S11. `test_mean_lifetime`: the integral of $R_{k/n}(e^{-t})$ over time agrees with the sum of $1/j$ to $1 \times 10^{-9}$ relative for four systems. Measured: within $2 \times 10^{-15}$, and mean lifetimes within $4 \times 10^{-12}$.
