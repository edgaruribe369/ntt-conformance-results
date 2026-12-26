# SPDX-License-Identifier: MIT
"""Independent finite oracle. Run with the path containing archive_plan.py.

Enumerate every archived subset and every allowed deletion pattern. Measure
gaps by sweeping surviving safe intervals directly on the continuous horizon.
No assumption about optimal selection, necessary constraints or batching is
imported from the solver.
"""
import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from random import Random


def losses(records, a, b):
    labels = sorted(set(label for _, _, label in records))
    indices = range(len(records))
    masks = set()
    for c in range(min(a, len(labels)) + 1):
        for groups in combinations(labels, c):
            remaining = [i for i in indices if records[i][2] not in groups]
            for k in range(min(b, len(remaining)) + 1):
                for singles in combinations(remaining, k):
                    masks.add(sum(1 << i for i in remaining if i not in singles))
    return masks


def plain(records, horizon, mask):
    end = largest = 0
    for i, (left, right, _) in enumerate(records):
        if mask & (1 << i):
            largest = max(largest, left - end)
            end = max(end, right)
    return max(largest, horizon - end)


def check(module, counts, records, horizon, a, b, deadlines):
    n = len(records)
    states = range(1 << n)
    patterns = losses(records, a, b)
    gaps = [plain(records, horizon, s) for s in states]
    adversarial = [max(gaps[s & m] for m in patterns) for s in states]
    counts['instances'] += 1
    counts['subsets'] += len(states)
    counts['subset-loss pairs'] += len(states) * len(patterns)
    actual = module.worst(list(records), horizon, a, b)
    case = records, horizon, a, b
    assert actual == adversarial[-1], (case, 'worst', actual, adversarial[-1])
    for limit in sorted(set(deadlines) | {adversarial[-1], max(0, adversarial[-1] - 1)}):
        best = min((s.bit_count() for s in states if adversarial[s] <= limit),
                   default=None)
        result = module.solve(list(records), horizon, limit, a, b)
        if best is None:
            assert result is None, (case, limit, result, best)
            counts['impossible'] += 1
            continue
        assert result is not None and len(result) == best, (case, limit, result, best)
        assert len(set(result)) == best, (case, limit, result)
        assert all(type(i) is int and 0 <= i < n for i in result), (case, limit, result)
        mask = sum(1 << i for i in result)
        assert adversarial[mask] <= limit, (case, limit, result, adversarial[mask])
        chosen = [records[i] for i in sorted(result)]
        assert module.worst(chosen, horizon, a, b) == adversarial[mask]
        counts['feasible'] += 1


def exhaustive(module):
    counts = Counter()
    for horizon in range(4):
        for n in range(4):
            ordered = list(combinations_with_replacement(range(horizon + 1), n))
            for left, right in product(ordered, repeat=2):
                if any(l > r for l, r in zip(left, right)):
                    continue
                for changes in product((0, 1), repeat=max(0, n - 1)):
                    records = tuple((l, r, sum(changes[:i]))
                                    for i, (l, r) in enumerate(zip(left, right)))
                    for a, b in product(range(3), repeat=2):
                        check(module, counts, records, horizon, a, b, range(horizon + 1))
    return counts


def varied(module):
    rng = Random(18485887)
    counts = Counter()
    for run in range(600):
        n = rng.randint(4, 9)
        horizon = rng.choice((1, 3, 8, 21, 90, 10**19))
        pairs = [sorted((rng.randint(0, horizon), rng.randint(0, horizon)))
                 for _ in range(n)]
        left = sorted(item[0] for item in pairs)
        right = sorted(item[1] for item in pairs)
        if run % 5 == 0:
            right = left
        group = 10
        records = []
        for l, r in zip(left, right):
            group += rng.choice((0, 0, 1, 8))
            records.append((l, r, group))
        a, b = rng.randrange(3), rng.randrange(3)
        if run % 31 == 0:
            a, b = (n + 1, 0) if run % 2 else (0, n + 2)
        check(module, counts, tuple(records), horizon, a, b,
              (0, 1, horizon, horizon + 1, rng.randint(0, horizon)))
    return counts


def example(module):
    records = [(0,14,0), (2,28,1), (4,30,1), (6,32,2), (8,34,2), (24,40,2)]
    def robust(indices):
        return max(plain(records, 40, sum(1 << i for i in indices) & m)
                   for m in losses(records, 1, 1))
    assert robust([0,2,4]) == 26
    assert robust([1,2,3,4]) == 12
    assert robust([0,1,2,3,4]) == 12
    assert all(robust(p) > 12 for p in combinations(range(6),3))
    assert all(robust([0,2,4,i]) > 12 for i in (1,3,5))
    assert module.worst(records, 40, 1, 1) == 12
    assert set(module.solve(records,40,12,1,1)) == {1,2,3,4}


def main():
    if not __debug__:
        raise RuntimeError("Run without optimization to enable assertions")
    sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
    import archive_plan
    example(archive_plan)
    print("Exhaustive grid", dict(exhaustive(archive_plan)), flush=True)
    print("Seeded samples", dict(varied(archive_plan)), flush=True)


if __name__ == "__main__":
    main()
