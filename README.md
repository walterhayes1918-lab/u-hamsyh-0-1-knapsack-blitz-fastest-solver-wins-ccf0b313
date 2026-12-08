# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/walterhayes1918-lab/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/walterhayes1918-lab/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver in pure Python 3.13 (standard library only),
built for least CPU time across instance shapes rather than one fixed method.

## Input and output

Standard input holds `T`, then per case `N W` followed by `N` lines of
`weight value`. The program prints one line per case: the exact maximum
total value within capacity `W`.

## How it stays fast

The solver picks its algorithm from the instance shape:

- **Meet-in-the-middle** for small item counts with large capacity.
- **Capacity or value DP** when that table is genuinely small, with
  weight-gcd scaling when the weights share a factor.
- **Branch-and-bound** with a fractional-knapsack upper bound (prefix sums
  plus binary search) for large uncorrelated instances, which usually
  proves optimality in milliseconds.
- **Count-bitsets** for the strongly correlated family where every value
  equals weight plus a constant — the case where search and DP both crawl.
- **Sparse Pareto frontier** as a fallback when the search explodes and
  the DP table is too large.
- Duplicate items are binary-split into bundles before solving.

Every path returns the exact optimum; approximations are never used.

## Run

```sh
python3 main.py < cases.txt
```

Verified locally against brute force on 4,000 fuzzed small cases and
against a naive capacity DP on generated families (uncorrelated, weakly
and strongly correlated, subset-sum, duplicate-heavy, small-capacity),
with exact agreement everywhere and speedups from about 30x to over
4,000x versus the naive DP where that baseline is feasible to run.
