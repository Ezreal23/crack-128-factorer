# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Ezreal23/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Ezreal23/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into primes, in non-decreasing
order with multiplicity, one line per input.

## How it works

- Factor 2 is stripped by trailing zeros; odd prime factors up to 1000
  are stripped with primorial gcd chunks (one C `gcd` per chunk instead
  of a Python trial-division loop), recovering the actual primes from
  the gcd itself.
- Remaining factors are tested with deterministic Miller-Rabin (proven
  base sets, smaller ones for smaller n; the 7-base set valid below
  2^64 for the rest), so pseudoprimes and Carmichael numbers are
  handled exactly.
- Perfect squares and cubes are split directly via `isqrt`/`cbrt`
  instead of Pollard rho.
- Everything else is split with Pollard-Brent rho with batched gcd and
  a deterministic polynomial sequence, so repeated runs are identical.
- Repeated inputs are cached.

## Run

```sh
python3 main.py
```

Reads the only file in `$MAKEFUN_INPUT_DIR` (or `/input`) and writes
the matching `.out` file to `$MAKEFUN_OUTPUT_DIR` (or `/output`).

## License

MIT — see [LICENSE](LICENSE).
