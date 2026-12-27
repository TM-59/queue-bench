/* TCP congestion avoidance: additive increase, multiplicative decrease (docs/theory/05-aimd.md).
 * Throughput is in segments per round trip; multiply by MSS / RTT for bytes per second. */
#ifndef AIMD_H
#define AIMD_H

#include <stdint.h>

/* The throughput sqrt(3 / 2) / sqrt(p) when every (1 / p)-th segment is lost. NaN unless
 * 0 < p < 1. */
double aimd_periodic(double p);

/* The throughput 1.3098... / sqrt(p) when every segment is lost with probability p, independently of
 * the others. NaN unless 0 < p < 1. */
double aimd_random(double p);

/* Simulate the window segment by segment: every segment takes 1 / w of a round trip and its
 * acknowledgment adds 1 / w to the window w; a loss halves w, but not below 1. Discard the segments
 * up to the 100th loss, then return the throughput over the next losses losses. The losses are 1 / p
 * segments apart when seed is 0, and random with probability p per segment otherwise. NaN unless
 * 0 < p < 1 and losses >= 1. */
double aimd_simulate(double p, long losses, uint64_t seed);

#endif
