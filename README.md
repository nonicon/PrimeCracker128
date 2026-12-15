# PrimeCracker128

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/nonicon/PrimeCracker128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/nonicon/PrimeCracker128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

PrimeCracker128 factors up to 128 integers below 2^62 into their prime
factors, as fast as possible in pure Python 3.13 (standard library only).

## How it works

- Powers of two are stripped with a trailing-zero count, and every prime
  factor up to 47 is stripped with a single gcd against their primorial,
  instead of fifteen Python-level trial divisions.
- Primality is decided by the deterministic seven-base Miller-Rabin test
  that is exact for every integer below 2^64, so strong pseudoprimes and
  Carmichael numbers are never misjudged.
- Perfect squares are split directly with an integer square root, turning
  the square of a 31-bit prime into two primality tests.
- The remaining composite cofactors are split with Pollard's rho using
  Brent's cycle search and batched gcds, run simultaneously for a batch
  of cofactors modulo their product. By the Chinese remainder theorem,
  one Python-level iteration loop modulo the product advances the rho
  search for every number in the batch at once, and a gcd against the
  product reveals a factor of whichever cofactor collided first. The
  last survivor of a batch resumes its search from the saved state
  instead of restarting.

## Run it

```sh
python3 -P -s main.py
```

The program reads the single `<id>.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) — first line `N`, then `N` integers — and writes the
prime factors of each, in non-decreasing order and separated by single
spaces, one line per integer, to `<id>.out` in `MAKEFUN_OUTPUT_DIR`
(default `/output`).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
