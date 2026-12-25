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
  (essential-set reduction, iterated with covered elements masked
  out and the universe remapped once at the end); duplicates,
  empty subsets and subsets contained in another subset are
  dropped. Elements are then relabelled by increasing degree,
  ties broken by weighted degree (total size of the subsets
  containing the element), so the least significant uncovered bit
  is always a minimum-degree element to branch on, and the
  subsets containing each element are largest first.
- **Bound.** A greedy cover with redundant picks stripped gives an
  upper bound. The lower bound is the larger of a top-sizes
  capacity bound (fewest largest subsets whose sizes reach the
  universe) and a greedy packing bound (elements no two of which
  share a subset each need a different subset). When the bounds
  meet, no search runs at all.
- **Search.** Iterative deepening: a depth-first decision search
  asks whether a cover with `k` subsets exists, for `k` from the
  lower bound upwards, branching on a minimum-degree uncovered
  element. Nodes prune with the packing bound and with a prefix
  capacity bound — `pref[k]`, the most elements any `k` subsets
  can cover, sharper than `k * maxsz` when subset sizes vary;
  each pick must add at least `pc - pref[k - 1]` new elements —
  and failed uncovered masks are memoised with the largest `k`
  they failed at. When the slack is at most 1, an eligible-subset
  variant additionally forward-checks that every uncovered
  element still lies in some subset that could be chosen,
  dropping branches that strand an element.

Implementation notes, from profiling passes over the hot paths:
the search closures bind the element table, neighbourhood masks,
prefix capacities and memo dict as default arguments, so each
node avoids closure-cell and attribute lookups. Preprocessing
sorts with the C-level `int.bit_count` key rather than a Python
lambda; the dominance filter caches kept subset sizes and they
are reused for the relabelling weights, the size table and the
prefix capacities; element lists are built largest-first
directly from the size-ordered subsets with neighbourhoods
accumulated in the same pass; and redundant greedy picks are
stripped by coverage counts instead of recomputed unions.

Variants that were benchmarked and rejected: packing ordered by
neighbourhood size, branch subsets sorted by gain at each node,
extra greedy tie-breaks, eligible forward-checking at larger slack,
branching on the element with fewest eligible subsets, branch
dominance/dedupe, incremental packing bounds, and descending from
the upper bound. A greedy LP-dual-ascent lower bound was also
measured and was too weak (average gap about 2.25) to help. A
later round also rejected dynamic branch-element selection
(minimum neighbourhood / fewest eligible subsets, at all depths
and shallow-only: per-node scans cost more than the smaller
tree saves), greedy node packing, packing-plus-residual-capacity
bounds, packing caches, multi-order root packing, element
dominance reduction, single-tree branch-and-bound, and
fractional-packing lower bounds from gradient/integer weight
search (stronger bounds, but the weight computation costs more
than the search it saves at these instance sizes). The
weighted-degree tie-break, prefix capacity bound, iterated essential
reduction and preprocessing fusions above were the survivors:
about 13% faster on the public examples and about 10% faster on
generated instances in the public size range, interleaved A/B.

## Verification

- All 4 public examples match the reference outputs exactly, twice
  in a row (deterministic, byte-identical).
- 1200 random small instances agree with brute-force enumeration.
- Generated instances (fixed-size, chance, hidden-cover,
  neighbourhood, mixed and fixed-count makers, both at the
  U 40 / M 64 cap and in the U 30-40 / M 42-64 range) were used
  for the variant comparisons above, with answers cross-checked
  against the previous solver on every suite.
