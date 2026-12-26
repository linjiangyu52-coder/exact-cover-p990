"""Exact minimum set cover: dual-weighted branch and bound.

Reads one batch file from the input directory and writes one answer
per instance to the output directory (stdin/stdout when run locally
with no input directory present).
"""
import os
import sys

sys.setrecursionlimit(10000)


def solve_one(U, raw_sets):
    full = (1 << U) - 1
    union = 0
    masks = []
    seen = set()
    for s in raw_sets:
        if s and s not in seen:
            seen.add(s)
            masks.append(s)
            union |= s
    if union != full:
        return -1
    if full == 0:
        return 0
    # Drop dominated sets: a set contained in another is never needed.
    masks.sort(key=lambda s: -s.bit_count())
    kept = []
    for s in masks:
        dominated = False
        for t in kept:
            if s & ~t == 0:
                dominated = True
                break
        if not dominated:
            kept.append(s)
    masks = kept

    # Essential elements: an element in exactly one set forces that set.
    forced = 0
    uncovered = full
    active = masks[:]
    while True:
        counts = [0] * U
        owner = [-1] * U
        for i, s in enumerate(active):
            m = s & uncovered
            while m:
                b = m & -m
                e = b.bit_length() - 1
                counts[e] += 1
                owner[e] = i
                m ^= b
        pick = -1
        rest = uncovered
        while rest:
            b = rest & -rest
            e = b.bit_length() - 1
            if counts[e] == 1:
                pick = owner[e]
                break
            rest ^= b
        if pick < 0:
            break
        forced += 1
        uncovered &= ~active[pick]
        if uncovered == 0:
            return forced
        active = [s for i, s in enumerate(active) if i != pick and s & uncovered]
    if uncovered == 0:
        return forced
    masks = [s & uncovered for s in active]
    masks = [s for s in masks if s]
    # Re-drop dominated after forcing.
    masks.sort(key=lambda s: -s.bit_count())
    kept = []
    for s in masks:
        if not any(s & ~t == 0 for t in kept):
            kept.append(s)
    masks = kept

    # Relabel elements by ascending degree so low bits are rarest.
    elems = []
    m = uncovered
    while m:
        b = m & -m
        elems.append(b.bit_length() - 1)
        m ^= b
    degree = {e: 0 for e in elems}
    for s in masks:
        mm = s
        while mm:
            b = mm & -mm
            degree[b.bit_length() - 1] += 1
            mm ^= b
    elems.sort(key=lambda e: degree[e])
    pos = {e: i for i, e in enumerate(elems)}
    n = len(elems)
    sets = []
    for s in masks:
        t = 0
        mm = s
        while mm:
            b = mm & -mm
            t |= 1 << pos[b.bit_length() - 1]
            mm ^= b
        sets.append(t)
    full = (1 << n) - 1

    by_elem = [[] for _ in range(n)]
    for s in sets:
        mm = s
        while mm:
            b = mm & -mm
            by_elem[b.bit_length() - 1].append(s)
            mm ^= b
    max_size = max(s.bit_count() for s in sets)
    # Conflict masks: elements sharing no set with e.  A clique in this
    # graph needs one distinct set per element (packing bound).
    conflict = [full] * n
    for s in sets:
        mm = s
        while mm:
            b = mm & -mm
            conflict[b.bit_length() - 1] &= ~s
            mm ^= b
    for e in range(n):
        conflict[e] &= ~(1 << e)

    # Greedy upper bound.
    rest = full
    ub = 0
    while rest:
        best = max(sets, key=lambda s: (s & rest).bit_count())
        rest &= ~best
        ub += 1
    # A second greedy pass with a size penalty sometimes beats the first.
    rest = full
    ub2 = 0
    while rest:
        best = max(sets, key=lambda s: (s & rest).bit_count() * 2 - s.bit_count())
        if not (best & rest):
            break
        rest &= ~best
        ub2 += 1
    if not rest and ub2 < ub:
        ub = ub2

    # Fractional packing (dual) weights: every set's weight sum <= 1,
    # so ceil(weight of uncovered) is a lower bound.  Greedy raising in
    # a few element orders, keep the heaviest total.
    set_index = {s: i for i, s in enumerate(sets)}
    elem_sets = [[set_index[s] for s in by_elem[e]] for e in range(n)]
    # Water-filling: raise every active element's weight at unit rate;
    # when a set saturates, its elements stop rising.  The result is a
    # maximal fractional packing, usually near the LP optimum.
    weights = [0.0] * n
    active = [True] * n
    load = [0.0] * len(sets)
    n_active = n
    while n_active:
        dt = None
        rates = [0] * len(sets)
        for i, s in enumerate(sets):
            r = 0
            mm = s
            while mm:
                b = mm & -mm
                if active[b.bit_length() - 1]:
                    r += 1
                mm ^= b
            rates[i] = r
            if r:
                cand_dt = (1.0 - load[i]) / r
                if dt is None or cand_dt < dt:
                    dt = cand_dt
        if dt is None or dt <= 0:
            break
        for e in range(n):
            if active[e]:
                weights[e] += dt
        for i in range(len(sets)):
            if rates[i]:
                load[i] += dt * rates[i]
        for i, s in enumerate(sets):
            if rates[i] and load[i] >= 1.0 - 1e-12:
                mm = s
                while mm:
                    b = mm & -mm
                    e = b.bit_length() - 1
                    if active[e]:
                        active[e] = False
                        n_active -= 1
                    mm ^= b
    best_total = sum(weights)
    # One greedy pass in degree order sometimes beats water-filling.
    w = [0.0] * n
    load = [0.0] * len(sets)
    for e in range(n):
        room = 1.0
        for i in elem_sets[e]:
            r = 1.0 - load[i]
            if r < room:
                room = r
        if room > 0:
            w[e] = room
            for i in elem_sets[e]:
                load[i] += room
    if sum(w) > best_total:
        weights = w
        best_total = sum(w)

    import math
    cand_pack = full
    pack0 = 0
    while cand_pack:
        b = cand_pack & -cand_pack
        pack0 += 1
        cand_pack &= conflict[b.bit_length() - 1]
    lb = max(-(-n // max_size), math.ceil(best_total - 1e-9), pack0)
    if lb >= ub:
        return forced + ub

    failed = {}

    def dfs(rest, slots, wsum):
        if rest == 0:
            return True
        if slots == 0:
            return False
        if wsum > slots + 1e-9:
            return False
        cnt = rest.bit_count()
        if cnt > slots * max_size:
            return False
        # Packing bound: greedy clique in the conflict graph.
        cand_pack = rest
        pack = 0
        while cand_pack:
            # Pick the candidate keeping the fewest conflicts alive is
            # costly to scan; the lowest bit is the rarest element.
            b = cand_pack & -cand_pack
            pack += 1
            if pack > slots:
                return False
            cand_pack &= conflict[b.bit_length() - 1]
        if slots == 1:
            return any(s & rest == rest for s in sets)
        prev = failed.get(rest)
        if prev is not None and prev >= slots:
            return False
        # Branch on the rarest uncovered element (lowest set bit after
        # relabelling is a good proxy; scan a few for the true minimum).
        cand = None
        scan = rest
        checked = 0
        while scan and checked < 6:
            b = scan & -scan
            e = b.bit_length() - 1
            lst = by_elem[e]
            if cand is None or len(lst) < len(cand):
                cand = lst
                if len(lst) <= 2:
                    break
            scan ^= b
            checked += 1
        ordered = sorted(cand, key=lambda s: -(s & rest).bit_count())
        # Skip a candidate whose uncovered part is contained in an
        # earlier candidate's: the larger one is never worse.
        pruned = []
        for s in ordered:
            g = s & rest
            if not any(g & ~(t & rest) == 0 for t in pruned):
                pruned.append(s)
        for s in pruned:
            gain = s & rest
            gw = 0.0
            mm = gain
            while mm:
                b = mm & -mm
                gw += weights[b.bit_length() - 1]
                mm ^= b
            if dfs(rest & ~s, slots - 1, wsum - gw):
                return True
        if prev is None or slots > prev:
            failed[rest] = slots
        return False

    for k in range(lb, ub):
        if dfs(full, k, best_total):
            return forced + k
    return forced + ub


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    it = iter(nums)
    t = next(it)
    out = []
    idx = 1
    # Index-based parse is faster than iterator for large batches.
    p = 1
    for _ in range(t):
        U = nums[p]
        M = nums[p + 1]
        p += 2
        raw = []
        for _ in range(M):
            k = nums[p]
            p += 1
            s = 0
            for _ in range(k):
                s |= 1 << nums[p]
                p += 1
            raw.append(s)
        out.append(str(solve_one(U, raw)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        answer = solve_batch(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(answer)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
