import os
import sys
sys.setrecursionlimit(10000)


def solve_one(universe, masks):
    """Exact minimum set cover count for one instance, or -1."""
    full = (1 << universe) - 1
    union = 0
    uniq = []
    seen = set()
    for m in masks:
        union |= m
        if m and m not in seen:
            seen.add(m)
            uniq.append(m)
    if union != full:
        return -1
    if full in seen:
        return 1

    # Drop dominated subsets: a subset of another never helps a minimum cover.
    uniq.sort(key=int.bit_count, reverse=True)
    kept = []
    for m in uniq:
        dominated = False
        for big in kept:
            if m & ~big == 0:
                dominated = True
                break
        if not dominated:
            kept.append(m)
    masks = kept

    # Take forced subsets (an element in exactly one subset) repeatedly.
    taken = 0
    uncovered = full
    while True:
        degree = [0] * universe
        owner = [-1] * universe
        for i, m in enumerate(masks):
            mm = m & uncovered
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                degree[e] += 1
                owner[e] = i
                mm ^= b
        forced = -1
        rest = uncovered
        while rest:
            b = rest & -rest
            e = b.bit_length() - 1
            if degree[e] == 1:
                forced = owner[e]
                break
            rest ^= b
        if forced < 0:
            break
        taken += 1
        uncovered &= ~masks[forced]
        if not uncovered:
            return taken
        masks = [m for m in masks if m & uncovered]

    # Restrict every subset to what is still uncovered, dedupe again.
    masks = list({m & uncovered for m in masks if m & uncovered})
    masks.sort(key=int.bit_count, reverse=True)
    max_size = masks[0].bit_count()
    need = uncovered.bit_count()

    # Candidates per element, largest first; conflict closure per element
    # (every element sharing a subset with it) for the packing bound.
    by_element = [[] for _ in range(universe)]
    conflict = [0] * universe
    for m in masks:
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            by_element[e].append(m)
            conflict[e] |= m
            mm ^= b
    degree = [len(by_element[e]) for e in range(universe)]

    def packing_bound(unc):
        bound = 0
        rest = unc
        while rest:
            b = rest & -rest
            e = b.bit_length() - 1
            bound += 1
            rest &= ~conflict[e]
        return bound

    # Dual weights: w[e] = 1/(largest subset holding e) is dual feasible
    # (every subset's weights sum to at most 1), so the weights of the
    # uncovered elements lower-bound the subsets still needed. Raise the
    # weights by dual ascent in a few orders and keep the best.
    max_sz = [0] * universe
    for m in masks:
        size = m.bit_count()
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            if size > max_sz[e]:
                max_sz[e] = size
            mm ^= b
    base_w = [1.0 / max_sz[e] if max_sz[e] else 0.0 for e in range(universe)]
    elements = [e for e in range(universe) if uncovered >> e & 1]
    orders = [sorted(elements, key=lambda e: degree[e]),
              sorted(elements, key=lambda e: -degree[e])]
    by_index = [[] for _ in range(universe)]
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            by_index[b.bit_length() - 1].append(i)
            mm ^= b
    weight = base_w
    best_wsum = sum(base_w[e] for e in elements)
    for order in orders:
        w = base_w[:]
        slack = []
        for m in masks:
            total = 0.0
            mm = m
            while mm:
                b = mm & -mm
                total += w[b.bit_length() - 1]
                mm ^= b
            slack.append(1.0 - total)
        for e in order:
            delta = min(slack[i] for i in by_index[e])
            if delta > 1e-12:
                w[e] += delta
                for i in by_index[e]:
                    slack[i] -= delta
        wsum = sum(w[e] for e in elements)
        if wsum > best_wsum:
            best_wsum = wsum
            weight = w
    lower = -(-need // max_size)
    pack = packing_bound(uncovered)
    if pack > lower:
        lower = pack
    w_lower = int(best_wsum - 1e-9)
    if best_wsum - w_lower > 1e-9:
        w_lower += 1
    if w_lower > lower:
        lower = w_lower

    # Greedy cover as the upper bound.
    greedy = 0
    rest = uncovered
    while rest:
        best_gain = -1
        best_mask = 0
        for m in masks:
            gain = (m & rest).bit_count()
            if gain > best_gain:
                best_gain = gain
                best_mask = m
        greedy += 1
        rest &= ~best_mask
    if greedy <= lower:
        return taken + greedy

    failed = {}
    deg_order = sorted(elements, key=lambda e: degree[e])
    bit = [1 << e for e in range(universe)]

    def search(unc, depth, _failed=failed, _by=by_element,
               _deg=deg_order, _bit=bit, _conf=conflict, _max=max_size):
        if not unc:
            return True
        if depth == 0:
            return False
        if _failed.get(unc, -1) >= depth:
            return False
        if unc.bit_count() > depth * _max:
            return False
        # packing bound, early exit
        bound = 0
        rest = unc
        while rest:
            b = rest & -rest
            bound += 1
            if bound > depth:
                _failed[unc] = depth
                return False
            rest &= ~_conf[b.bit_length() - 1]
        best_e = -1
        for e in _deg:
            if unc & _bit[e]:
                best_e = e
                break
        gains = []
        for m in _by[best_e]:
            g = m & unc
            gains.append((g.bit_count(), g, m))
        gains.sort(reverse=True)
        if depth == 1:
            return gains[0][0] == unc.bit_count()
        seen_gains = []
        for _, g, m in gains:
            dominated = False
            for sg in seen_gains:
                if g & ~sg == 0:
                    dominated = True
                    break
            if dominated:
                continue
            seen_gains.append(g)
            if search(unc & ~m, depth - 1):
                return True
        if _failed.get(unc, -1) < depth:
            _failed[unc] = depth
        return False

    for k in range(lower, greedy):
        if search(uncovered, k):
            return taken + k
    return taken + greedy


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    it = iter(map(int, data.split()))
    total = next(it, 0)
    answers = []
    for _ in range(total):
        universe = next(it)
        count = next(it)
        masks = []
        for _ in range(count):
            k = next(it)
            mask = 0
            for _ in range(k):
                mask |= 1 << next(it)
            masks.append(mask)
        answers.append(str(solve_one(universe, masks)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
