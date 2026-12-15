# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun · u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/seviragrup45/divisor-sum-128-fastest/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/seviragrup45/divisor-sum-128-fastest/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Bounty: https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063

Reads `N` (1..128) followed by `N` integers `X` (2..2^62-1) from
`/input/<id>.in` and writes, for each `X`, the sum of all its positive
divisors to `/output/<id>.out`. With no `/input` file present it falls
back to stdin/stdout for local testing. Pure Python standard library.

## How it works

The divisor sum is multiplicative, so each `X` is factored and the
answer is the product over prime powers `p**e` of
`(p**(e+1) - 1) // (p - 1)` (just `p + 1` when `e == 1`, so a prime
`X` answers `X + 1` directly). Factoring is layered cheapest-first:

- **Grouped-gcd trial division**: primes below 1000 are grouped so each
  group's product fits in 62 bits; one `gcd` per group replaces one
  modulo per prime, and only a group that hits is scanned prime by
  prime, counting exponents as it divides.
- **Perfect squares** are caught with `isqrt` and factored once through
  the root with doubled exponents.
- **Deterministic Miller-Rabin** with tiered proven base sets
  (`2, 7, 61` below 4,759,123,141; five small bases below
  2,152,302,898,747; the 7-base set proven for all `n < 2**64` above
  that), so primality is exact, never probabilistic.
- **Brent's Pollard rho** splits the remaining composites: a short
  Fermat probe first for close factors, then rho with the difference
  product accumulated 16 unrolled steps at a time before each `gcd`.
  Seeds are fixed, so runs are deterministic.
- **Pollard p-1 shot**: if rho runs long (the smaller factor is
  probably large), one `pow(2, lcm(1..6000), n)` — executed in C —
  is tried; it splits `n` whenever a prime factor `p` has 6000-smooth
  `p - 1`. The bound was tuned by measurement against 3000/10000/30000.
- **Caches**: duplicate inputs answer from a dict, and prime/split
  verdicts for cofactors are remembered across inputs.

Input is parsed from raw bytes in one `split`/`map(int, ...)` pass and
the output is joined and written once.

## Local test

```sh
printf '3\n12\n999999937\n1000000016000000063\n' | python3 main.py
```

Expected output:

```text
28
999999938
1000000018000000080
```

## License

MIT — see [LICENSE](LICENSE).
