"""Exact 0/1 knapsack solver, tuned for CPU time.

Reads T cases from stdin. Each case gives N and W, then N lines of
weight and value. Prints the exact maximum total value per case.

Strategy is chosen per instance shape:
  * meet-in-the-middle for small item counts with large capacity,
  * capacity DP or value DP when that table is genuinely small,
  * branch-and-bound with a fractional-knapsack upper bound otherwise,
    falling back to a sparse Pareto frontier if the search explodes.
"""

import sys
from bisect import bisect_right
from math import gcd


def _dp_capacity(items, cap):
    dp = [0] * (cap + 1)
    for w, v in items:
        if w > cap:
            continue
        dp[w:] = [a if a >= b + v else b + v for a, b in zip(dp[w:], dp)]
    return dp[cap]


def _dp_value(items, cap, total_value):
    inf = cap + 1
    dp = [inf] * (total_value + 1)
    dp[0] = 0
    for w, v in items:
        dp[v:] = [a if a <= b + w else b + w for a, b in zip(dp[v:], dp)]
    best = 0
    for value in range(total_value, -1, -1):
        if dp[value] <= cap:
            best = value
            break
    return best


def _meet_in_middle(items, cap):
    half = len(items) // 2
    left = [(0, 0)]
    for w, v in items[:half]:
        left += [(sw + w, sv + v) for sw, sv in left if sw + w <= cap]
    right = [(0, 0)]
    for w, v in items[half:]:
        right += [(sw + w, sv + v) for sw, sv in right if sw + w <= cap]
    right.sort()
    pareto_w = []
    pareto_v = []
    best_v = -1
    for w, v in right:
        if v > best_v:
            pareto_w.append(w)
            pareto_v.append(v)
            best_v = v
    best = 0
    for w, v in left:
        idx = bisect_right(pareto_w, cap - w) - 1
        total = v + pareto_v[idx]
        if total > best:
            best = total
    return best


def _subset_sum_bitset(items, cap):
    bits = 1
    mask = (1 << (cap + 1)) - 1
    for w, _ in items:
        bits |= (bits << w) & mask
    return bits.bit_length() - 1


def _affine_bitset(items, cap, bonus):
    """Exact solver when every value equals weight + bonus (bonus > 0).

    The objective is used_weight + bonus * item_count, so for each count
    we keep a bitset of achievable weights and read off the best fill.
    """
    weights = sorted(w for w, _ in items)
    used = 0
    count = 0
    for w in weights:
        if used + w <= cap:
            used += w
            count += 1
    best = used + bonus * count
    running = 0
    max_count = 0
    for w in weights:
        running += w
        if running <= cap:
            max_count += 1
        else:
            break
    min_count = max(0, (best - cap) // bonus)
    # bits[k] holds achievable weights for k items, offset by the sum of
    # the k smallest weights, so the bitsets narrow as k grows.
    prefix = [0] * (max_count + 1)
    for k in range(max_count):
        prefix[k + 1] = prefix[k] + weights[k]
    masks = [(1 << (cap - prefix[k] + 1)) - 1 for k in range(max_count + 1)]
    bits = [0] * (max_count + 1)
    bits[0] = 1
    for w in weights:
        for k in range(max_count - 1, -1, -1):
            source = bits[k]
            if source:
                shift = w + prefix[k] - prefix[k + 1]
                if shift >= 0:
                    bits[k + 1] |= (source << shift) & masks[k + 1]
                else:
                    bits[k + 1] |= (source >> -shift) & masks[k + 1]
    for k in range(min_count, max_count + 1):
        if bits[k]:
            candidate = prefix[k] + bits[k].bit_length() - 1 + bonus * k
            if candidate > best:
                best = candidate
    return best


def _sparse_frontier(items, cap, state_cap=30000):
    weights = [0]
    values = [0]
    for w, v in items:
        merged_w = []
        merged_v = []
        i = 0
        j = 0
        size = len(weights)
        best_v = -1
        while i < size or j < size:
            if j >= size or (i < size and weights[i] <= weights[j] + w):
                cw = weights[i]
                cv = values[i]
                i += 1
            else:
                cw = weights[j] + w
                if cw > cap:
                    j = size
                    continue
                cv = values[j] + v
                j += 1
            if cv > best_v:
                if merged_w and merged_w[-1] == cw:
                    merged_v[-1] = cv
                else:
                    merged_w.append(cw)
                    merged_v.append(cv)
                best_v = cv
        weights = merged_w
        values = merged_v
        if len(weights) > state_cap:
            return None
    return values[-1]


def _branch_and_bound(items, cap, node_cap=250000):
    ordered = sorted(items, key=lambda item: item[1] / item[0], reverse=True)
    n = len(ordered)
    ws = [w for w, _ in ordered]
    vs = [v for _, v in ordered]
    prefix_w = [0] * (n + 1)
    prefix_v = [0] * (n + 1)
    for i in range(n):
        prefix_w[i + 1] = prefix_w[i] + ws[i]
        prefix_v[i + 1] = prefix_v[i] + vs[i]

    # Incumbent: ratio-greedy, then try to fill the leftover space.
    best = 0
    room = cap
    taken = [False] * n
    for i in range(n):
        if ws[i] <= room:
            taken[i] = True
            room -= ws[i]
            best += vs[i]
    for i in range(n):
        if not taken[i] and ws[i] <= room:
            taken[i] = True
            room -= ws[i]
            best += vs[i]
    single = max(vs)
    if single > best:
        best = single

    stack = [(0, cap, 0)]
    nodes = 0
    while stack:
        i, room, value = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if value > best:
            best = value
        if i >= n:
            continue
        # Fractional-knapsack upper bound over items[i:].
        k = bisect_right(prefix_w, prefix_w[i] + room, i + 1, n + 1) - 1
        bound = value + (prefix_v[k] - prefix_v[i])
        if k < n:
            leftover = room - (prefix_w[k] - prefix_w[i])
            bound += leftover * vs[k] / ws[k]
        if int(bound + 1e-9) <= best:
            continue
        stack.append((i + 1, room, value))
        if ws[i] <= room:
            stack.append((i + 1, room - ws[i], value + vs[i]))
    return best


def _group_duplicates(items, cap):
    counts = {}
    for item in items:
        counts[item] = counts.get(item, 0) + 1
    if len(counts) == len(items):
        return items
    grouped = []
    for (w, v), count in counts.items():
        bundle = 1
        while count:
            take = bundle if bundle < count else count
            if w * take <= cap:
                grouped.append((w * take, v * take))
            count -= take
            bundle <<= 1
    return grouped


def solve_one(raw_items, cap):
    base = 0
    items = []
    total_w = 0
    total_v = 0
    for w, v in raw_items:
        if v <= 0:
            continue
        if w <= 0:
            base += v
            cap -= w
            continue
        if w <= cap:
            items.append((w, v))
            total_w += w
            total_v += v
    if not items:
        return base
    if total_w <= cap:
        return base + total_v
    cap = min(cap, total_w)
    n_items = len(items)
    if n_items >= 50 and n_items * min(cap, total_v) > 600000:
        # Strongly correlated family: value == weight + constant. Check
        # before duplicate grouping, which would break the pattern. The
        # count-bitset solver crushes both search and the capacity table.
        bonus = items[0][1] - items[0][0]
        if bonus >= 0 and all(v - w == bonus for w, v in items):
            if bonus == 0:
                return base + _subset_sum_bitset(items, cap)
            if cap <= 2000000:
                return base + _affine_bitset(items, cap, bonus)
    if len(items) >= 400:
        items = _group_duplicates(items, cap)
    n = len(items)

    # Scale the capacity table down when weights share a factor.
    if cap <= 400000:
        g = cap
        for w, _ in items:
            g = gcd(g, w)
            if g == 1:
                break
        if g > 1:
            scaled = [(w // g, v) for w, v in items]
            return base + _dp_capacity(scaled, cap // g)

    dp_cost = n * min(cap, total_v)
    if n <= 38 and dp_cost > 400000:
        return base + _meet_in_middle(items, cap)
    if dp_cost <= 600000:
        if cap <= total_v:
            return base + _dp_capacity(items, cap)
        return base + _dp_value(items, cap, total_v)
    if cap <= 60000 and n * cap <= 40000000:
        # A modest table beats a search that may wander.
        result = _branch_and_bound(items, cap, node_cap=60000)
        if result is not None:
            return base + result
        return base + _dp_capacity(items, cap)
    result = _branch_and_bound(items, cap,
                               node_cap=80000 if dp_cost <= 30000000 else 250000)
    if result is not None:
        return base + result
    if n <= 44:
        return base + _meet_in_middle(items, cap)
    if dp_cost > 150000000:
        result = _sparse_frontier(items, cap)
        if result is not None:
            return base + result
    if cap <= total_v:
        return base + _dp_capacity(items, cap)
    return base + _dp_value(items, cap, total_v)


def solve_text(data):
    numbers = iter(map(int, data.split()))
    try:
        cases = next(numbers)
    except StopIteration:
        return ""
    answers = []
    for _ in range(cases):
        try:
            n = next(numbers)
            cap = next(numbers)
        except StopIteration:
            break
        items = []
        for _ in range(n):
            try:
                w = next(numbers)
                v = next(numbers)
            except StopIteration:
                break
            items.append((w, v))
        answers.append(str(solve_one(items, cap)))
    return "\n".join(answers)


def main() -> None:
    data = sys.stdin.buffer.read()
    output = solve_text(data)
    if output:
        sys.stdout.write(output + "\n")


if __name__ == "__main__":
    main()
