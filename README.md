# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Frrostless/makefun-crack-1215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Frrostless/makefun-crack-1215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Prime factorization of up to 128 integers below 2^62, in one Python
file, built for speed:

- Factors of two are stripped by trailing-zero count.
- Trial division by primes below 1000 is batched into primorial
  chunks whose product fits in 62 bits, so one C-level `gcd` per
  chunk replaces a Python loop over every prime.
- Primality uses deterministic Miller-Rabin with tiered proven base
  sets: 3 bases below 7.6e10, 4 bases below 2.2e13, and Sinclair's
  7 bases below 2^64.
- Perfect squares and cubes are detected exactly (`isqrt`, and a
  float cube root verified by cubing), so prime powers never reach
  the rho stage.
- Remaining composite cores are split with Pollard's rho (Brent's
  cycle search, gcd every 128 steps). Several cores are walked at
  once modulo their product: one loop step advances every core in
  the batch, a single gcd reveals whichever core split, and solved
  cores are removed from the modulus while the walk continues.

The walk is fully deterministic (polynomial `x*x+1`, fixed start,
deterministic restarts), so repeated runs write identical bytes.

## Run

On the grader the program reads the single file in `/input` and
writes the matching file in `/output`:

```bash
python3 -P -s main.py
```

For a local check it falls back to stdin/stdout when `/input` is
absent:

```bash
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## Bounty

https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb
