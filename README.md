# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Jhoni1098/makefun-set-cover-blitz-bce0e499/rank.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Jhoni1098/makefun-set-cover-blitz-bce0e499/reward.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover for a batch of instances (U <= 40, M <= 64,
T <= 64), in pure standard-library Python (`main.py`).

## Method

Subsets and universes are integer bitmasks. Each instance goes through:

1. **Reductions** — empty, duplicate and dominated subsets (a subset of
   another subset) are dropped; an element occurring in exactly one
   subset forces that subset. This repeats until stable. An element in
   no subset means the answer is `-1`.
2. **Component split** — elements linked by sharing a subset form
   connected components; no subset crosses a boundary, so component
   optima are solved independently and summed.
3. **Lower bound** — the best of: a counting bound (largest subset
   sizes), integral packings of pairwise incompatible elements, and
   greedy fractional packings (dual-feasible element weights whose sum
   over any subset is at most 1), each under several orderings. A greedy
   cover gives the upper bound; if they meet, no search is needed.
4. **Iterative-deepening decision search** — for k = bound, bound+1, …
   a depth-first search decides whether k subsets can cover, branching
   DLX-style on the uncovered element contained in the fewest subsets,
   with dominated branches removed, forced degree-one moves applied
   inline, and three node bounds (largest-gain counting, incompatible
   packing with early exit, and size). Failed uncovered masks are
   memoised against the largest budget that already failed for them.

The first feasible k is the exact optimum.

## I/O

As graded, the program reads the single `/input/<id>.in` file and writes
`/output/<id>.out`, one answer per line. With no `/input` file present it
falls back to standard input / standard output, so the public sample can
be checked locally:

```text
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

prints `2` then `-1`.
