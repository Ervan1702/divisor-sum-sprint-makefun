# Divisor Sum Sprint — fastest exact sigma in Python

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
3. Deterministic Miller-Rabin for n < 2^64 (the seven known bases),
   ordered largest-first so strong pseudoprimes to small bases fail on
   the first modular exponentiation instead of passing several.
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
