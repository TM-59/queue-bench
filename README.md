# queue-bench

Computer and systems engineering in C11: queueing, caching, scheduling, congestion control and reliability, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook (`docs/theory`) with a figure, the function that implements it and the test that checks it numerically.

## Status

Work in progress. The first model and the theory handbook skeleton come in M1.

## Planned models

Computer and systems engineering: M/M/1 queue and Little's law, M/M/c queue and the Erlang C formula, Cache hit rates under LRU, CPU scheduling policies, TCP congestion control (AIMD), Series and parallel reliability, Weibull lifetimes and MTBF, Consistent hashing load balance, Amdahl's law.

## License

MIT, see [LICENSE](LICENSE).
