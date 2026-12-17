# Divisor Sum Sprint — fastest exact sigma in Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Ervan1702/divisor-sum-sprint-makefun/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Ervan1702/divisor-sum-sprint-makefun/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entered on [make.fun](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

Reads N and N integers X (2 <= X < 2^62) from the single `.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`) and writes sigma(X), the sum of all
positive divisors of X, one exact integer per line, to the matching `.out`
file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

## Method

Per number, cheapest test first:

1. The factor 2 is stripped by trailing zeros.
2. One C-level `gcd` against the primorial of the odd primes below 1000
   reveals every small prime factor at once. Primes and hard semiprimes,
   which have none, skip 167 Python-level trial divisions; when the gcd
   is nontrivial, only the primes inside it are extracted, with exponents.
3. Deterministic Miller-Rabin, size-adaptive: {2, 7, 61} below 2^32,
   {2, 3, 5, 7, 11} below 2,152,302,898,747, and the seven known bases
   for n < 2^64 above that, ordered largest-first so strong pseudoprimes
   to small bases fail on the first modular exponentiation instead of
   passing several. A remainder under 1009^2 with no small factor left
   is prime outright and skips the test.
4. A perfect-square check with `isqrt` runs before Pollard rho, so
   squares and even prime powers factor through their root with doubled
   exponents.
5. Remaining composites go to Pollard rho in Brent's form with the gcd
   batched every 128 steps; if a cycle closes without a factor, the
   polynomial constant changes deterministically and the search restarts,
   so numbers built to defeat x^2 + 1 from 2 are still factored.

Sigma is the exact multiplicative product of (p^(e+1) - 1) / (p - 1) over
the factorization, in unbounded integers, so sums past 2^64 stay exact.
Repeated inputs are answered from a cache. Standard library only, no
network, one file.
