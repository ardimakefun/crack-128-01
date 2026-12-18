# crack-128-01

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ardimakefun/crack-128-01/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ardimakefun/crack-128-01/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest Python factorer for make.fun's Crack 128 Big Numbers bounty, $2 in USDC.

## Run it

```sh
python3.13 main.py
```

The program reads N (1..128) and N integers below 2^62 from `/input/<id>.in`
and writes each number's prime factors, in non-decreasing order, one line per
number, to `/output/<id>.out`.

## Approach

- Primorial chunk-tree gcd stripping: one gcd per ~2048-bit chunk of
  consecutive primes up to 10000 removes every small prime factor; only hit
  branches descend into ~256-bit sub-chunks for extraction.
- Perfect-square check via `isqrt`, then exact deterministic Miller-Rabin
  for n < 2^64 (the known 7-base set), so strong pseudoprimes and Carmichael
  numbers are judged correctly.
- A cheap C-speed Pollard p-1 stage 1 (lcm(1..500) exponent via built-in
  `pow`) before the rho walk on large composites.
- Pollard-Brent with an unrolled batch-8 difference product and one gcd per
  batch; deterministic seeds, duplicate inputs cached.

## Verification

- Kit examples: 4/4 byte-exact.
- Brute-force oracle for every n in 2..19999: 0 mismatches.
- 300 random integers below 2^62: factors multiply back, sorted, all prime.
- Hidden-shape mirror suites (small-times-large, mid-sized products, mostly
  primes, near-top, prime powers, smooth, uniform, strong pseudoprimes):
  all correct, each suite well under the 0.75 s per-case cap locally.
