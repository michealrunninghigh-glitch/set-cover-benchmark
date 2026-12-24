"""Exact minimum set cover, tuned for speed.

Each instance: a universe of U <= 40 elements and M <= 64 subsets;
the answer is the size of a smallest cover, or -1 when some element
is in no subset.  One answer per line, instances in input order.
The batch is read from the one .in file in the input directory and
answers are written to the matching .out file in the output
directory (MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR, else /input and
/output).

Method
------
* Subsets become int bitmasks.  An element lying in exactly one
  subset forces that subset into every cover (essential-set
  reduction, applied recursively); duplicates, empty subsets and
  subsets contained in another subset are dropped.
* Elements are relabelled by increasing degree, so the least
  significant uncovered bit is always a minimum-degree element to
  branch on, and branch subsets are tried largest first.
* Bounds: a greedy cover with redundant picks stripped is the upper
  bound; the lower bound is the larger of a top-sizes capacity bound
  (fewest largest subsets whose sizes reach U) and a greedy packing
  bound (elements no two of which share a subset each need a
  different subset).
* Iterative deepening: a depth-first decision search asks whether a
  cover with k subsets exists, for k from the lower bound upwards.
  It branches on a minimum-degree uncovered element over the subsets
  containing it, prunes with the packing bound and with capacity
  slack (each chosen subset must add at least largest-slack new
  elements), and memoises failed uncovered masks.  When the slack
  is at most 1, an eligible-subset variant additionally
  forward-checks that every uncovered element still lies in some
  subset that could be chosen.

Implementation notes: the search closures bind the element table,
neighbourhoods, maximum subset size and memo dict as default
arguments, so the per-node hot path does no closure or attribute
lookups; the capacity-slack threshold is computed directly from
the uncovered count.  Preprocessing sorts with the C-level
int.bit_count key and caches kept subset sizes during the
dominance filter instead of recomputing them in the inner loop.
None of this changes the search tree, only repeated work.
"""

import os


def _greedy_ub(ms, full, maxsz):
    """Greedy cover size, with redundant picks stripped."""
    unc = full
    picks = []
    while unc:
        pc = unc.bit_count()
        cap = maxsz if maxsz < pc else pc
        best = 0
        bestv = -1
        for m in ms:
            v = (m & unc).bit_count()
            if v > bestv:
                bestv = v
                best = m
                if v >= cap:
                    break
        unc &= ~best
        picks.append(best)
    changed = True
    while changed and len(picks) > 1:
        changed = False
        for i in range(len(picks)):
            rest = 0
            for j, p in enumerate(picks):
                if j != i:
                    rest |= p
            if rest == full:
                del picks[i]
                changed = True
                break
    return len(picks)


def solve_instance(u, masks):
    if u == 0:
        return 0
    full = (1 << u) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1

    # Essential subsets: dedupe first so copies cannot hide an
    # element that lies in exactly one distinct subset.
    masks = [m for m in dict.fromkeys(masks) if m]
    deg = [0] * u
    sole = [-1] * u
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            deg[e] += 1
            sole[e] = i
            mm ^= b
    pick = -1
    for e in range(u):
        if deg[e] == 1:
            pick = sole[e]
            break
    if pick >= 0:
        covered = masks[pick]
        remap = [-1] * u
        new_u = 0
        for e in range(u):
            if not (covered >> e) & 1:
                remap[e] = new_u
                new_u += 1
        if new_u == 0:
            return 1
        rest = []
        for i, m in enumerate(masks):
            if i == pick:
                continue
            nm = 0
            mm = m & ~covered
            while mm:
                b = mm & -mm
                nm |= 1 << remap[b.bit_length() - 1]
                mm ^= b
            if nm:
                rest.append(nm)
        return 1 + solve_instance(new_u, rest)

    # Drop subsets contained in a larger one (largest first).
    # int.bit_count as the sort key keeps the key calls in C, and
    # the kept sizes are cached alongside ms so the inner loop
    # never recomputes a size it already knows.  Kept sizes are
    # non-increasing, so the first kept subset no larger than m
    # ends the scan: m cannot be strictly contained in it or in
    # anything after it (duplicates were removed above).
    uniq = sorted(masks, key=int.bit_count, reverse=True)
    ms = []
    kept_sizes = []
    for m in uniq:
        size = m.bit_count()
        dominated = False
        for kept, kept_size in zip(ms, kept_sizes):
            if kept_size == size:
                break
            if m & ~kept == 0:
                dominated = True
                break
        if not dominated:
            ms.append(m)
            kept_sizes.append(size)

    # Relabel elements by increasing degree.
    deg = [0] * u
    for m in ms:
        mm = m
        while mm:
            b = mm & -mm
            deg[b.bit_length() - 1] += 1
            mm ^= b
    order = sorted(range(u), key=deg.__getitem__)
    pos = [0] * u
    for new, old in enumerate(order):
        pos[old] = new
    relabelled = []
    for m in ms:
        nm = 0
        mm = m
        while mm:
            b = mm & -mm
            nm |= 1 << pos[b.bit_length() - 1]
            mm ^= b
        relabelled.append(nm)
    ms = relabelled

    sizes = sorted(map(int.bit_count, ms), reverse=True)
    maxsz = sizes[0]
    elem = [[] for _ in range(u)]
    for m in ms:
        mm = m
        while mm:
            b = mm & -mm
            elem[b.bit_length() - 1].append(m)
            mm ^= b
    elem = [tuple(sorted(x, key=int.bit_count, reverse=True))
            for x in elem]
    neigh = []
    for e in range(u):
        acc = 0
        for m in elem[e]:
            acc |= m
        neigh.append(acc)
    neigh = tuple(neigh)

    ub = _greedy_ub(ms, full, maxsz)

    # Capacity lower bound, then packing lower bound.
    lb = 0
    acc = 0
    while acc < u:
        acc += sizes[lb]
        lb += 1
    x = full
    c = 0
    while x:
        b = x & -x
        c += 1
        x &= ~neigh[b.bit_length() - 1]
    if c > lb:
        lb = c
    if lb >= ub:
        return ub

    memo = {}

    # The search closures bind elem/neigh/maxsz/memo as default
    # arguments: they are final by now, memo is the same dict
    # object throughout, and default-argument lookup is faster
    # than closure-cell plus attribute lookup on every node.
    def can(unc, k, _elem=elem, _neigh=neigh, _maxsz=maxsz,
            _memo=memo, _memo_get=memo.get):
        if unc == 0:
            return True
        if k <= 0:
            return False
        pc = unc.bit_count()
        if k * _maxsz < pc:
            return False
        if k <= _memo_get(unc, -1):
            return False
        e = (unc & -unc).bit_length() - 1
        if k == 1:
            for m in _elem[e]:
                if m & unc == unc:
                    return True
            _memo[unc] = k
            return False
        c = 0
        x = unc
        while x:
            b = x & -x
            c += 1
            if c > k:
                _memo[unc] = k
                return False
            x &= ~_neigh[b.bit_length() - 1]
        # Each pick must add at least this many new elements, or
        # the remaining k - 1 picks cannot reach pc even at the
        # maximum subset size: need = maxsz - slack, with
        # slack = k * maxsz - pc, i.e. pc - (k - 1) * maxsz.
        need = pc - (k - 1) * _maxsz
        for m in _elem[e]:
            g = m & unc
            if g.bit_count() >= need and can(unc & ~g, k - 1):
                return True
        _memo[unc] = k
        return False

    def can_eligible(unc, k, elig, _neigh=neigh, _maxsz=maxsz,
                     _memo=memo, _memo_get=memo.get):
        # Like can(), but elig holds only subsets that could still be
        # chosen; used when the capacity slack is tiny.  A branch is
        # dropped when some uncovered element lies in no remaining
        # eligible subset.
        if unc == 0:
            return True
        if k <= 0:
            return False
        if k * _maxsz < unc.bit_count():
            return False
        if k <= _memo_get(unc, -1):
            return False
        e = (unc & -unc).bit_length() - 1
        bit = 1 << e
        if k == 1:
            for m in elig:
                if m & bit and m & unc == unc:
                    return True
            _memo[unc] = k
            return False
        c = 0
        x = unc
        while x:
            b = x & -x
            c += 1
            if c > k:
                _memo[unc] = k
                return False
            x &= ~_neigh[b.bit_length() - 1]
        for m in elig:
            if not m & bit:
                continue
            new_unc = unc & ~m
            if new_unc == 0:
                return True
            child_pc = new_unc.bit_count()
            if (k - 1) * _maxsz < child_pc:
                continue
            # Same slack algebra as can(): the next pick must add
            # at least child_pc - (k - 2) * maxsz new elements.
            need = child_pc - (k - 2) * _maxsz
            new_elig = []
            covered = 0
            for other in elig:
                if other is m:
                    continue
                g = other & new_unc
                if g.bit_count() >= need:
                    new_elig.append(other)
                    covered |= g
            if covered != new_unc:
                continue
            if can_eligible(new_unc, k - 1, tuple(new_elig)):
                return True
        _memo[unc] = k
        return False

    for k in range(lb, ub):
        slack = k * maxsz - u
        if slack <= 1:
            need = maxsz - slack
            elig = tuple(m for m in ms if m.bit_count() >= need)
            covered = 0
            for m in elig:
                covered |= m
            ok = covered == full and can_eligible(full, k, elig)
        else:
            ok = can(full, k)
        if ok:
            return k
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = list(map(int, fh.read().split()))
        answers = []
        if data:
            idx = 1
            for _ in range(data[0]):
                u, mcount = data[idx], data[idx + 1]
                idx += 2
                masks = []
                for _ in range(mcount):
                    k = data[idx]
                    idx += 1
                    mask = 0
                    for _ in range(k):
                        mask |= 1 << data[idx]
                        idx += 1
                    masks.append(mask)
                answers.append(str(solve_instance(u, masks)))
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            if answers:
                fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
