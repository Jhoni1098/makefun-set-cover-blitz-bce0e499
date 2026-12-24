#!/usr/bin/env python3
"""Exact minimum set cover, batch form.

Method (distinct from a plain set-by-set branch and bound):
  * reduction loop -- duplicate / dominated subsets are dropped and
    elements occurring in exactly one subset force that subset;
  * the reduced instance is split into connected components, which are
    solved independently and summed;
  * a lower bound comes from a greedy *fractional packing* (a feasible
    dual solution: element weights whose sum over any subset is <= 1),
    strengthened by integral packings of pairwise incompatible elements
    under several orderings;
  * optimality is then settled by iterative deepening: a decision search
    for a cover with k subsets, k = bound, bound+1, ..., branching on the
    uncovered element contained in the fewest subsets (DLX-style column
    choice), with dominated branches removed and failed uncovered-masks
    memoised against the largest remaining budget that already failed.
Only the standard library is used; subsets and universes are int bitmasks.
"""
import os
import sys
from math import ceil


# --------------------------------------------------------------------------
# reductions
# --------------------------------------------------------------------------

def maximal(sets):
    """Keep only subsets not contained in another (duplicates collapse).

    Equal-size subsets can only dominate each other by being equal, so a
    size group is only checked against strictly larger kept subsets --
    for the common uniform-size instance this is just deduplication.
    """
    sets = sorted(set(sets), key=int.bit_count, reverse=True)
    kept = []
    i = 0
    while i < len(sets):
        size = sets[i].bit_count()
        j = i
        group = []
        while j < len(sets) and sets[j].bit_count() == size:
            s = sets[j]
            for t in kept:
                if s & ~t == 0:      # s subset of a larger kept set
                    break
            else:
                group.append(s)
            j += 1
        kept.extend(group)
        i = j
    return kept


def reduce_instance(universe, sets):
    """Force essential subsets and drop dominated ones until stable.

    Returns (forced_count, remaining_universe, remaining_sets) where the
    remaining sets are restricted to the remaining universe.
    """
    forced = 0
    mask = universe
    sets = [s & mask for s in sets if s & mask]
    while mask:
        sets = maximal(sets)
        # element degrees inside the current family
        deg = {}
        owner = {}
        m = mask
        while m:
            lsb = m & -m
            deg[lsb.bit_length() - 1] = 0
            m ^= lsb
        for s in sets:
            x = s
            while x:
                lsb = x & -x
                e = lsb.bit_length() - 1
                deg[e] += 1
                owner[e] = s
                x ^= lsb
        essential = None
        for e, d in deg.items():
            if d == 1:
                essential = owner[e]
                break
        if essential is None:
            break
        forced += 1
        mask &= ~essential
        sets = [s & mask for s in sets if s & mask]
    return forced, mask, sets


def components(mask, sets):
    """Split (mask, sets) into connected components.

    Two elements are linked when some subset contains both.  No subset
    crosses a component boundary, so component optima add up.
    """
    # conflict[e] = union of subsets containing e; by_elem[e] = those subsets
    conflict = {}
    by_elem = {}
    for s in sets:
        x = s
        while x:
            lsb = x & -x
            e = lsb.bit_length() - 1
            conflict[e] = conflict.get(e, 0) | s
            by_elem.setdefault(e, []).append(s)
            x ^= lsb
    parts = []
    rest = mask
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            x = frontier
            while x:
                lsb = x & -x
                nxt |= conflict[lsb.bit_length() - 1]
                x ^= lsb
            frontier = nxt & rest & ~comp
            comp |= frontier
        parts.append((comp, [s for s in sets if s & comp]))
        rest &= ~comp
    return parts, by_elem, conflict


# --------------------------------------------------------------------------
# one connected component
# --------------------------------------------------------------------------

class Component:
    __slots__ = ("mask", "sets", "by_elem", "order", "conflict",
                 "max_size", "failed", "by_elem_idx")

    def __init__(self, mask, sets, by_elem=None, conflict=None):
        self.mask = mask
        self.sets = sets
        self.max_size = max(s.bit_count() for s in sets)
        if by_elem is None:
            by_elem = {}
            conflict = {}
            for s in sets:
                x = s
                while x:
                    lsb = x & -x
                    e = lsb.bit_length() - 1
                    by_elem.setdefault(e, []).append(s)
                    conflict[e] = conflict.get(e, 0) | s
                    x ^= lsb
        # branch candidates for an element: largest subsets first
        for lst in by_elem.values():
            lst.sort(key=int.bit_count, reverse=True)
        self.by_elem = by_elem
        self.conflict = conflict
        # elements by ascending degree: branching / packing order
        self.order = sorted(by_elem, key=lambda e: (len(by_elem[e]), e))
        self.failed = {}
        index = {s: i for i, s in enumerate(sets)}
        self.by_elem_idx = {e: [index[s] for s in lst]
                            for e, lst in by_elem.items()}

    # ---- bounds ------------------------------------------------------
    def packing_bound(self, mask, order=None):
        """Greedy maximal set of elements no two sharing a subset."""
        conflict = self.conflict
        rest = mask
        count = 0
        for e in (self.order if order is None else order):
            bit = 1 << e
            if rest & bit:
                count += 1
                rest &= ~conflict[e]
                if not rest:
                    break
        return count

    def fractional_bound(self, mask, order):
        """Greedy dual-feasible weights; ceil of their sum is a bound."""
        slack = [1.0] * len(self.sets)
        by_elem_idx = self.by_elem_idx
        total = 0.0
        for e in order:
            if not (mask >> e) & 1:
                continue
            idxs = by_elem_idx[e]
            delta = min(slack[i] for i in idxs)
            if delta > 0.0:
                total += delta
                for i in idxs:
                    slack[i] -= delta
        return ceil(total - 1e-9)

    def root_bound(self):
        mask = self.mask
        bound = ceil(mask.bit_count() / self.max_size)
        # counting bound: largest gains first until they reach |mask|
        gains = sorted((s.bit_count() for s in self.sets), reverse=True)
        need, acc = mask.bit_count(), 0
        for i, g in enumerate(gains, 1):
            acc += g
            if acc >= need:
                bound = max(bound, i)
                break
        orders = [self.order, self.order[::-1],
                  sorted(self.order, key=lambda e: self.conflict[e].bit_count()),
                  sorted(self.order,
                         key=lambda e: -self.conflict[e].bit_count())]
        # a few deterministic shuffles for the packing / dual bounds
        elems = list(self.order)
        seed = mask.bit_count() * 2654435761 + len(self.sets)
        for _ in range(2):
            shuffled = elems[:]
            for i in range(len(shuffled) - 1, 0, -1):
                seed = (seed * 6364136223846793005 + 1442695040888963407) \
                    & 0xFFFFFFFFFFFFFFFF
                j = (seed >> 33) % (i + 1)
                shuffled[i], shuffled[j] = shuffled[j], shuffled[i]
            orders.append(shuffled)
        for order in orders:
            bound = max(bound, self.packing_bound(mask, order))
        for order in orders:
            bound = max(bound, self.fractional_bound(mask, order))
        return bound

    # ---- upper bound ---------------------------------------------------
    def greedy(self):
        mask = self.mask
        sets = self.sets
        count = 0
        while mask:
            best, best_gain = 0, -1
            for s in sets:
                g = (s & mask).bit_count()
                if g > best_gain:
                    best, best_gain = s, g
            mask &= ~best
            count += 1
        return count

    # ---- decision search ---------------------------------------------
    def solve(self):
        lower = self.root_bound()
        upper = self.greedy()
        if lower >= upper:
            return upper
        # Capture everything the recursion needs in locals: this is the
        # hot loop, and attribute lookups would dominate it.
        sets = self.sets
        by_elem = self.by_elem
        failed = self.failed
        max_size = self.max_size
        # (element bit, element, conflict mask) in ascending-degree order
        scan = [(1 << e, e, self.conflict[e]) for e in self.order]

        def can(mask, budget):
            """True iff `mask` can be covered by at most `budget` subsets."""
            # forced moves: an uncovered element of degree one
            while True:
                if not mask:
                    return True
                if budget <= 0:
                    return False
                for bit, e, _conf in scan:
                    if mask & bit:
                        break
                cands = by_elem[e]
                if len(cands) == 1:
                    mask &= ~cands[0]
                    budget -= 1
                    continue
                break
            bits = mask.bit_count()
            if bits <= budget:
                return True        # one subset per element always works
            if bits > budget * max_size:
                return False
            seen = failed.get(mask)
            if seen is not None and seen >= budget:
                return False
            # counting bound: even the `budget` largest gains (counting
            # overlaps twice, so an overestimate) must reach `bits`
            gains = sorted([(s & mask).bit_count() for s in sets],
                           reverse=True)
            if sum(gains[:budget]) < bits:
                failed[mask] = budget
                return False
            # packing bound, with early exit in both directions
            rest = mask
            count = 0
            for bit, _e, conf in scan:
                if rest & bit:
                    count += 1
                    if count > budget:
                        failed[mask] = budget
                        return False
                    rest &= ~conf
                    if not rest or count + rest.bit_count() <= budget:
                        break
            # branch on the rarest uncovered element; drop branches whose
            # gain is contained in another branch's gain, largest first
            kept = []
            for s in cands:
                gain = s & mask
                for _neg, other_gain, _s in kept:
                    if gain & ~other_gain == 0:
                        break
                else:
                    kept.append((-gain.bit_count(), gain, s))
            kept.sort()
            for _neg, _gain, s in kept:
                if can(mask & ~s, budget - 1):
                    return True
            if seen is None or budget > seen:
                failed[mask] = budget
            return False

        for k in range(lower, upper):
            if can(self.mask, k):
                return k
        return upper


def solve_instance(u, sets):
    universe = (1 << u) - 1
    union = 0
    for s in sets:
        union |= s
    if union != universe:
        return -1
    forced, mask, rest = reduce_instance(universe, sets)
    if not mask:
        return forced
    total = forced
    parts, by_elem, conflict = components(mask, rest)
    if len(parts) == 1:
        total += Component(mask, rest, by_elem, conflict).solve()
        return total
    for comp_mask, comp_sets in parts:
        elems = [e for e in by_elem if (comp_mask >> e) & 1]
        total += Component(
            comp_mask, comp_sets,
            {e: by_elem[e] for e in elems},
            {e: conflict[e] for e in elems}).solve()
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out = []
    for _ in range(nums[0]):
        u, m = nums[pos], nums[pos + 1]
        pos += 2
        sets = []
        for _ in range(m):
            k = nums[pos]
            pos += 1
            s = 0
            for e in nums[pos:pos + k]:
                s |= 1 << e
            pos += k
            sets.append(s)
        out.append(str(solve_instance(u, sets)))
    return "\n".join(out) + "\n"


def main():
    in_dir, out_dir = "/input", "/output"
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        answer = solve(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(answer)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
