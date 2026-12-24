# Exact Set Cover Benchmark (Python)

[![make.fun bounty](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/michealrunninghigh-glitch/set-cover-benchmark/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/michealrunninghigh-glitch/set-cover-benchmark/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python (standard library only), tuned
for least CPU time. For every instance in the input batch it writes
the size of a smallest cover of the universe, or `-1` when some
element is in no subset.

## How it works

The solver works in three stages per instance: reduce, bound, then
search.

- **Reduce.** Subsets are Python `int` bitmasks. An element lying in
  exactly one subset forces that subset into every cover
  (essential-set reduction, applied recursively on the uncovered
  remainder); duplicates, empty subsets and subsets contained in
  another subset are dropped. Elements are then relabelled by
  increasing degree, so the least significant uncovered bit is
  always a minimum-degree element to branch on, and the subsets
  containing each element are pre-sorted largest first.
- **Bound.** A greedy cover with redundant picks stripped gives an
  upper bound. The lower bound is the larger of a top-sizes
  capacity bound (fewest largest subsets whose sizes reach the
  universe) and a greedy packing bound (elements no two of which
  share a subset each need a different subset). When the bounds
  meet, no search runs at all.
- **Search.** Iterative deepening: a depth-first decision search
  asks whether a cover with `k` subsets exists, for `k` from the
  lower bound upwards, branching on a minimum-degree uncovered
  element. Nodes prune with the packing bound and with capacity
  slack — each pick must add enough new elements that the
  remaining picks can still reach the uncovered count even at the
  maximum subset size — and failed uncovered masks are memoised
  with the largest `k` they failed at. When the slack is at most
  1, an eligible-subset variant additionally forward-checks that
  every uncovered element still lies in some subset that could be
  chosen, dropping branches that strand an element.

Implementation notes, from a profiling pass over the hot paths:
the search closures bind the element table, neighbourhood masks,
maximum subset size and memo dict as default arguments, so each
node avoids closure-cell and attribute lookups, and the slack
threshold is computed directly from the uncovered count
(`need = pc - (k - 1) * maxsz`) instead of via an intermediate
slack value. Preprocessing sorts with the C-level `int.bit_count`
key rather than a Python lambda, and the dominance filter caches
kept subset sizes instead of recomputing them in its inner loop.
These changes remove repeated work only; the search tree, branch
order and answers are unchanged.

Variants that were benchmarked and rejected: packing ordered by
neighbourhood size, branch subsets sorted by gain at each node,
extra greedy tie-breaks, eligible forward-checking at larger slack,
branching on the element with fewest eligible subsets, branch
dominance/dedupe, incremental packing bounds, and descending from
the upper bound. A greedy LP-dual-ascent lower bound was also
measured and was too weak (average gap about 2.25) to help.

## Verification

- All 4 public examples match the reference outputs exactly, twice
  in a row (deterministic, byte-identical).
- 600 random small instances agree with brute-force enumeration.
- 240 generated large instances (fixed-size, chance, hidden-cover,
  neighbourhood and fixed-count makers, U 30-40, M 42-64) were used
  for the variant comparisons above.
