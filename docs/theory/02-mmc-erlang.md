# 2. The M/M/c queue and the Erlang C formula

A call centre, a pool of worker threads, a row of checkouts with one line: customers wait in one queue for whichever of $c$ servers is free next. How many servers are needed so that few customers wait, and how long do the unlucky ones wait? The measured numbers quoted here are printed by `make test` or taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S03 — The probability of waiting is Erlang C

**Statement.** Customers arrive as a Poisson process of rate $\lambda$ and are served first come first served by $c$ servers with exponential service times of rate $\mu$. With the offered load $a = \lambda / \mu$ and the load per server $\rho = a / c < 1$, an arriving customer has to wait with probability

$$C(c, a) = \frac{a^c / c!}{(1 - \rho) \sum_{n=0}^{c-1} a^n / n! + a^c / c!},$$

and the mean number waiting and the mean wait over all customers are

$$L_q = C(c, a)\,\frac{\rho}{1 - \rho}, \qquad W_q = \frac{C(c, a)}{c\mu - \lambda}.$$

For $c = 1$ this is the M/M/1 queue: $C = \rho$.

![Probability of waiting against the load per server](figures/erlang-c.svg)

*Figure: the probability of waiting against the load per server for 1, 2, 5 and 10 servers, from the formula (lines) and from `mmc_simulate` (dots, the mean over 20 replications).*

**Assumptions and where they break.** Poisson arrivals, exponential service times, identical servers, one line, nobody gives up. Callers who hang up shorten the queue (Erlang A); separate lines for each server make everyone wait longer.

**Derivation outline.** With $n$ customers in the system $\min(n, c)$ servers work. The flows between states $n - 1$ and $n$ balance, $\lambda p_{n-1} = \min(n, c)\,\mu\, p_n$, so $p_n = p_0\, a^n / n!$ up to $n = c$ and $p_{c+n} = \rho^n p_c$ beyond. Normalising gives $p_0$, and by PASTA the probability of waiting is $p_c + p_{c+1} + \dots = p_c / (1 - \rho)$, which is $C(c, a)$. $L_q = \sum_n n\, p_{c+n}$ and Little's law give the rest. Adan and Resing, *Queueing Systems* (2015), sections 5.1 and 5.2.

**Code.** `erlang_c` in `src/erlang.c` uses the recursion of the Erlang B formula, $B_0 = 1$, $B_n = a B_{n-1} / (n + a B_{n-1})$, and $C = B_c / (1 - \rho(1 - B_c))$, so that no factorial overflows. `mmc_theory` returns the averages. `mmc_simulate` keeps the time at which each server becomes free; a customer takes the one that is free first.

**Check.** `test_erlang_c`: 1900 pairs of $c \le 100$ and $\rho$ against the formula summed term by term, to $1 \times 10^{-12}$ relative; $C(1, a) = a$; the ten values of Table 5.1 of Adan and Resing ($\rho = 0.9$) to the two decimals printed there. `test_mmc_theory`: the averages at another service rate. `test_mmc_simulation`: for $(c, \rho) = (1, 0.8), (2, 0.7), (5, 0.8), (10, 0.9)$ the formula lies inside the 99.9 % interval of the simulated fraction of customers that wait, and $W_q$ inside that of the mean wait, with half-widths of at most 3 % and 8 %. Measured: the sum within $2.5 \times 10^{-15}$; waiting probabilities 0.80004 ± 0.00145, 0.57658 ± 0.00165, 0.55372 ± 0.00270 and 0.66850 ± 0.00439 against 0.80000, 0.57647, 0.55411 and 0.66873.

## S04 — Those who wait, wait an exponential time

**Statement.** In the queue of S03,

$$P(W_q > t) = C(c, a)\, e^{-(c\mu - \lambda)\, t}, \qquad t \ge 0.$$

A customer who has to wait at all waits $1 / (c\mu - \lambda)$ on average, whatever $C$ is.

![Distribution of the wait](figures/wait-tail.svg)

*Figure: the probability of waiting longer than $t$, on a logarithmic axis, for 1, 2 and 5 servers at $\rho = 0.8$: straight lines of slope $-(c\mu - \lambda)$ from the formula, dots from `mmc_simulate`.*

**Assumptions and where they break.** Those of S03. The order of service matters here, unlike for the mean wait: last come first served has the same mean and a much longer tail.

**Derivation outline.** A customer who finds $c + n$ others waits for $n + 1$ departures, which follow each other at rate $c\mu$ because all servers are busy. Given a wait, $n$ is geometric with ratio $\rho$, and a geometric number of exponential times of rate $c\mu$ is again exponential, of rate $c\mu(1 - \rho) = c\mu - \lambda$. Adan and Resing, section 5.3.

**Code.** `mmc_wait_tail` in `src/erlang.c`; `mmc_simulate` counts the customers who wait longer than a given time.

**Check.** `test_wait_tail`: the tail at four times against the formula, to $1 \times 10^{-12}$ relative, and its integral, by Simpson's rule, against $W_q$ to $1 \times 10^{-9}$. `test_mmc_simulation`: the fraction of customers that wait longer than $1 / (c\mu - \lambda)$ has $C(c, a) / e$ inside its 99.9 % interval, with a half-width of at most 8 %. `test_erlang_refuses`: bad input is refused. Measured: tail within $4.5 \times 10^{-16}$, integral within $5.6 \times 10^{-11}$.
