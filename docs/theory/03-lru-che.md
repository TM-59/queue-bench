# 3. Hit rates of an LRU cache

A cache keeps the few items that fit and hopes that the next request is for one of them. Least recently used (LRU) throws out the item whose last request is longest ago. Which fraction of the requests does it serve? For a tiny cache the answer is an exact sum; for a real one the Che approximation gives it from a single equation. The measured numbers quoted here are printed by `make test` or taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S05 — The exact hit rate of LRU under independent requests

**Statement.** Let every request be for item $i$ with probability $q_i$, independently of the past. In the steady state an LRU cache of capacity $C$ holds the items $i_1, \dots, i_C$, from the most to the least recently used, with probability

$$\pi(i_1, \dots, i_C) = \prod_{k=1}^{C} \frac{q_{i_k}}{1 - q_{i_1} - \dots - q_{i_{k-1}}},$$

and the hit rate is $h = \sum \pi(i_1, \dots, i_C)\,(q_{i_1} + \dots + q_{i_C})$ over all ordered choices of $C$ different items. For $C = 1$ it is $\sum q_i^2$.

![Hit rate of small caches](figures/lru-small.svg)

*Figure: the hit rate against the capacity for 8 items with Zipf popularity of exponent 0, 0.8 and 1.2: exact (lines through the exact values at $C = 1, \dots, 7$) and from `lru_simulate` (dots).*

**Assumptions and where they break.** Requests are independent and the popularity does not change (the independent reference model), and all items have the same size. Real requests cluster in time, which raises the hit rate of LRU.

**Derivation outline.** Read the requests backwards from now. The most recently used item is the last request: item $i$ with probability $q_i$. The next one in the cache is the first earlier request for a different item, which is $j$ with probability $q_j / (1 - q_{i_1})$, and so on. The next request is independent of the content, so it is a hit with probability $q_{i_1} + \dots + q_{i_C}$. The sum has $n! / (n - C)!$ terms, which is why it is of use for small caches only.

**Code.** `lru_simulate` in `src/lru.c` keeps the items in a doubly linked list in the order of their last use, with a table from item to list entry, and draws the requests with an alias table (Walker), in constant time. `zipf_popularity` gives $q_i \propto 1 / i^\alpha$.

**Check.** `test_lru_exact`: for six caches of 2 to 8 items the exact sum, written out in the test, lies inside the 99.9 % interval of 20 replications of 600000 requests, with a half-width of at most 0.5 %. Measured: 0.71799 ± 0.00057 against 0.71796 for 4 of 8 items with exponent 1.2. `test_zipf_popularity`: the popularities sum to 1 and follow the power law, to $1 \times 10^{-12}$. `test_lru_refuses`: bad input is refused.

## S06 — The Che approximation

**Statement.** Let $t_C$ be the root of

$$\sum_{i=1}^{n} \bigl(1 - e^{-q_i t}\bigr) = C.$$

Then item $i$ is found in the cache with probability close to $1 - e^{-q_i t_C}$, and the hit rate is close to

$$h \approx \sum_{i=1}^{n} q_i\,\bigl(1 - e^{-q_i t_C}\bigr).$$

For $n = 10000$ items with Zipf popularity of exponent 0.8 or 1.2 and capacities from 100 to 3000 the simulated hit rate is within 2 % of it.

![Hit rate against the capacity](figures/lru-che.svg)

*Figure: the hit rate of a cache for 10000 items against the logarithm of its capacity, for Zipf exponents 0.8 and 1.2: Che approximation (lines) and `lru_simulate` (dots).*

**Assumptions and where they break.** Those of S05. The approximation replaces a random time by a constant, which is good when many items of small popularity fill the cache together. It is not exact: for exponent 1.2 and a capacity of 1 or 3 items it is 6 % and 3 % too low.

**Derivation outline.** Let requests for item $i$ come as a Poisson process of rate $q_i$. An item is still in the cache if fewer than $C$ other items have been requested since its last request, that is, if that request is less than $T_C$ ago, where $T_C$ is the time in which $C$ different items are requested. The expected number of different items requested in a time $t$ is $\sum (1 - e^{-q_i t})$; taking $T_C$ as the constant $t_C$ at which this expectation equals $C$, and the same for all items, gives the statement. Fricker, Robert and Roberts, *A versatile and accurate approximation for LRU cache performance* (arXiv:1202.3974), section 3.1, equations (1) and (2), who attribute it to Che, Tung and Wang and explain why it works.

**Code.** `che_time` in `src/lru.c` finds the root by bisection, since the sum grows with $t$; `che_hit_rate` sums the hit rates.

**Check.** `test_che_time`: the root satisfies the equation, and the hit rate is the sum above, to $1 \times 10^{-9}$ relative for 12 caches; for equal popularities it is $C / n$. `test_che_hit_rate`: for exponents 0.8 and 1.2 and capacities 100, 300, 1000 and 3000 the mean of 20 replications of 600000 requests after 100000 discarded ones is within 2 % of the approximation, with a 99.9 % half-width of at most 0.5 %. Measured: equation within $6.3 \times 10^{-13}$; hit rates from 0.01 % to 0.07 % above the approximation.
