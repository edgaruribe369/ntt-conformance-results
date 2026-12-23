# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent projections of finite histories, including the continuous clock.

Run python3 -B verify.py alongside solver.py or pass its directory. No I/O
beyond importing that module and printing a summary. The enumeration does
not use a jump recurrence or restrict the two endpoints in advance.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
import sys


def legal(v, g, k, w, base, mode):
    # Any violating half-open interval can be shifted to its first event.
    d = base if mode == 'long' else g
    return (all(b-a >= d and a < b for a, b in zip(v, v[1:]))
            and (mode == 'short' or
                 all(sum(u <= x < u+w for x in v) <= k for u in v)))


@lru_cache(maxsize=8192)
def continuous(a, b, r, g, k, w):
    # Flooring keeps all half-open spacing/quota inequalities because the
    # right-hand sides are integral. g >= 1 preserves strict ordering.
    return [v for v in combinations(range(a, b+1), r)
            if legal(v, g, k, w, g, 'both')]


def oracle(t, r, g, k, w, base):
    short, long = [], []
    for v in combinations(t, r):
        if legal(v, g, k, w, base, 'short'):
            short.append(v)
        if legal(v, g, k, w, base, 'long'):
            long.append(v)
    both = continuous(t[0], t[-1], r, g, k, w) if short and long else []
    tests = {}
    for u in range(max(r-2, 0)+1):
        for marks in combinations(range(2, r), u):
            if not both:
                tests[marks] = False
                continue
            positions = sorted({0, r-1} | {i-1 for i in marks})
            def projected(group):
                return {tuple(x[j] for j in positions) for x in group}
            agree = projected(short) & projected(long)
            tests[marks] = bool(agree and agree.intersection(projected(both)))
    return tests


def legal_answer(answer, t, r, g, k, w, marks, base):
    if len(answer) != 3:
        return False
    for vector, mode in zip(answer, ('short', 'long', 'both')):
        if (len(vector) != r or not legal(vector, g, k, w, base, mode)
                or (mode != 'both' and not set(vector).issubset(t))):
            return False
    return all(len({v[i-1] for v in answer}) == 1 for i in (1, r, *marks))


def parameter_grid():
    # Every nonempty subset of [0,7], normalized by translation (min = 0).
    rules = [(1,1,0,0), (1,1,4,1), (2,2,4,0), (2,2,5,1), (2,2,5,2),
             (2,3,8,0), (3,2,7,2), (3,2,8,1), (3,3,11,0), (4,4,1,2)]
    for mask in range(128):
        t = (0,)+tuple(i+1 for i in range(7) if mask & (1 << i))
        # Different translations for different masks are immaterial.
        t = tuple(x - (mask % 7) for x in t)
        for params in rules:
            yield t, range(1, len(t)+2), params
    # Longer calendars exercise nontrivial, including multirank, obstructions.
    for offsets in [(0,1,3,5,7), (0,1,2,4,5,6), (0,1,3,4,6,7),
                    (0,2,4,5,7), (0,1,3,5,6,7)]:
        for distance in (9, 10, 12):
            t = tuple(offsets)+tuple(x+distance for x in offsets)
            yield t, range(4,9), (2,2,5,1)


    # Directed regression cases found by searching for even minimum costs.
    # The verifier still enumerates every feasible history from scratch.
    yield (0,1,4,5,6,8,11,13,15,17,18), range(8,9), (2,4,10,1)
    yield (0,3,5,8,9,10,11,13,14,17,19,21), range(7,8), (3,3,10,1)
    yield (0,2,3,5,6,7,9,11,13,14), range(7,8), (2,3,7,1)


def verify(subject):
    totals = Counter()
    obstruction = Counter()
    for t, lengths, (g, k, w, base) in parameter_grid():
        totals['calendar_rules'] += 1
        predictions = subject.spectrum(t, lengths[-1], g, k, w, base=base)
        for r in lengths:
            totals['count_tests'] += 1
            args = t, r, g, k, w
            truths = oracle(*args, base)
            expected = min((len(m) for m, feasible in truths.items()
                            if not feasible), default=None)
            obstruction[str(expected)] += 1
            if predictions[r-1] != expected:
                raise ArithmeticError(('spectrum', args, base, expected, predictions))
            result = subject.minimum(*args, base=base)
            if result is None:
                if expected is not None:
                    raise ArithmeticError(('missed exclusion', args, base, expected))
            else:
                chosen = tuple(result)
                if len(chosen) != expected or truths.get(chosen, True):
                    raise ArithmeticError(('bad exclusion', args, base, chosen, expected))
            for marks, possible in truths.items():
                totals['rank_subsets'] += 1
                got = subject.witness(*args, marks, base=base)
                if possible != (got is not None) or (possible and not
                    legal_answer(got, *args, marks, base)):
                    raise ArithmeticError(('bad witness', args, marks, base, got))
                totals['feasible_subsets'] += possible
    return {'totals': dict(totals), 'minimum_marks_None_is_feasible': dict(obstruction)}


if __name__ == '__main__':
    if len(sys.argv) > 1:
        sys.path.insert(0, sys.argv[1])
    import solver
    print(json.dumps(verify(solver), indent=2, sort_keys=True))
