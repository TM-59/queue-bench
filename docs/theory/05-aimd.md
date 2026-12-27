# 5. TCP congestion control

A TCP sender does not know how fast the network is. It lets its window grow by one segment per round trip until a segment is lost, halves it, and starts again. This rule, additive increase and multiplicative decrease (AIMD), fixes how the throughput depends on the loss rate: with its square root. The measured numbers quoted here are printed by `make test` or taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

Throughput is counted in segments per round trip; $B$ in bytes per second is that number times $\mathrm{MSS} / \mathrm{RTT}$.

## S09 — Periodic losses: 1.22 MSS / (RTT √p)

**Statement.** If exactly every $(1/p)$-th segment is lost, the window runs through a sawtooth between $W/2$ and $W = \sqrt{8 / (3p)}$, and the throughput is

$$B = \sqrt{\tfrac{3}{2}}\; \frac{\mathrm{MSS}}{\mathrm{RTT}\, \sqrt{p}} \approx 1.22\, \frac{\mathrm{MSS}}{\mathrm{RTT}\, \sqrt{p}}.$$

![Congestion window over time](figures/aimd-window.svg)

*Figure: the window against time for $p = 0.001$: periodic losses, a sawtooth between 25.8 and 51.6 segments, and random losses at the same rate, both simulated segment by segment.*

**Assumptions and where they break.** The connection is long and always in congestion avoidance, the round trip time is constant, every segment is acknowledged, and a loss costs half the window and nothing else. At loss rates of a few percent the window is so small that losses end in timeouts, and the throughput falls below the law. A receiver that acknowledges only every other segment lowers the constant by $\sqrt 2$.

**Derivation outline.** From $W/2$ to $W$ the window needs $W/2$ round trips and sends the area under the line, $\frac{W}{2} \cdot \frac{3W}{4} = \frac{3}{8} W^2$ segments. That is one loss, so $\frac{3}{8} W^2 = 1/p$, which gives $W$; dividing $1/p$ segments by $W/2$ round trips gives $\sqrt{3/(2p)}$. Mathis, Semke, Mahdavi and Ott, *The macroscopic behavior of the TCP congestion avoidance algorithm*, Computer Communication Review 27 (1997), section 2, equations (1) to (3).

**Code.** `aimd_periodic` in `src/aimd.c`; `aimd_simulate` with seed 0 plays the window segment by segment: a segment takes $1/w$ of a round trip, and its acknowledgment adds $1/w$ to $w$.

**Check.** `test_aimd_periodic`: the simulated throughput is within 1 % of the law for $p = 10^{-3}, 10^{-4}, 10^{-5}$ and within 5 % for $p = 10^{-2}$; the constant rounds to the 1.22 of Table 1 of the paper. Measured: 0.018 % at $10^{-3}$ and less below, 0.17 % at $10^{-2}$.

## S10 — Random losses: 1.31 MSS / (RTT √p)

**Statement.** If every segment is lost with probability $p$, independently of the others, the throughput for small $p$ is

$$B = c\, \frac{\mathrm{MSS}}{\mathrm{RTT}\, \sqrt{p}}, \qquad c = \sqrt{\frac{2}{\pi}} \prod_{k=0}^{\infty} \frac{1 - 4^{-(k+1)}}{1 - \frac{1}{2}\, 4^{-k}} = 1.3098\dots$$

![Throughput times the square root of the loss rate](figures/aimd-throughput.svg)

*Figure: throughput in segments per round trip, multiplied by $\sqrt p$, against the logarithm of the loss rate: the two laws, which make it a constant (lines), and `aimd_simulate` (dots). Above $p = 0.01$ the window is only a few segments and the simulation leaves the laws.*

**Assumptions and where they break.** Those of S09, and losses that do not depend on the window. Drops at a full queue come when the window is large, which makes them more regular than random ones.

**Derivation outline.** Let $w$ be the window and $Y = p w^2 / 2$. An acknowledgment adds $1/w$ to $w$, so $w^2/2$ grows by one per segment, and $Y$ by one per $1/p$ segments, the mean distance of two losses. For small $p$ that distance is exponential, and a loss divides $Y$ by 4. Just before a loss therefore $Y = N_0 + N_1/4 + N_2/16 + \dots$ with independent exponential $N_k$ of mean 1, and because losses hit segments at random, this is the distribution of $Y$ over all segments. A segment takes $1/w = \sqrt{p / (2Y)}$ of a round trip, so the throughput is $\sqrt{2/p}\, / E[Y^{-1/2}]$. With $E[e^{-sY}] = \prod_k 1 / (1 + 4^{-k}s)$,

$$E[Y^{-1/2}] = \frac{1}{\sqrt\pi} \int_0^\infty \frac{s^{-1/2}\, ds}{\prod_{k \ge 0} (1 + 4^{-k} s)} = \sqrt{\pi}\, \prod_{k \ge 0} \frac{1 - \frac{1}{2} 4^{-k}}{1 - 4^{-(k+1)}},$$

where the last step is Ramanujan's integral for such products; the test evaluates the integral numerically instead of relying on it. Mathis et al. list the constant 1.31 for random losses in Table 1.

**Code.** `aimd_random` in `src/aimd.c`; `aimd_simulate` with a seed other than 0 draws the distance of the losses from the geometric distribution.

**Check.** `test_aimd_random`: the constant agrees with the integral, evaluated by the trapezoidal rule, to $1 \times 10^{-10}$ relative and rounds to 1.31; the law lies inside the 99.9 % interval of 20 replications for $p = 10^{-3}$ (5000 losses each, half-width at most 1.5 %) and $p = 10^{-4}$ (1000 losses each, at most 3 %). `test_aimd_refuses`: bad input is refused. Measured: $41.39 \pm 0.31$ against 41.42 and $131.6 \pm 2.1$ against 131.0 segments per round trip.
