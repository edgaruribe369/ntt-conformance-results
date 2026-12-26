"""Independent finite verification by direct client downloads.

Usage: python3 -B direct_check.py /directory/containing/planner.py
No network access. All test cases are synthetic and use no real credentials.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import combinations, combinations_with_replacement, product
from collections import Counter
from pathlib import Path
from random import Random
import sys


def subsets(items, limit):
    for k in range(min(limit, len(items)) + 1):
        yield from combinations(items, k)


def evaluate(sizes, weights, full, counters):
    """Map (published menu, object loss allowed) to worst download savings
    for each budget of lost clients. No assumptions on size monotonicity.
    """
    clients = [i for i,w in enumerate(weights) for _ in range(w)]
    erasures = list(subsets(range(len(clients)),len(clients)))
    result = {}
    for chosen in subsets(range(len(sizes)),len(sizes)):
        counters["menus"] += 1
        rows = []
        for fail in subsets(chosen,1):
            # Directly find the smallest usable current object per client.
            prices = [min([full]+[sizes[j] for j in chosen if j <= i and j not in fail])
                      for i in clients]
            scores = [None]*(len(clients)+1)
            for lost in erasures:
                paid = sum(full if i in lost else charge for i,charge in enumerate(prices))
                saving = len(clients)*full-paid
                k = len(lost)
                if scores[k] is None or scores[k]>saving:
                    scores[k] = saving
            counters["menu_object_client_patterns"] += len(erasures)
            rows.append([min(scores[:k+1]) for k in range(len(scores))])
        result[chosen,False] = rows[0]
        result[chosen,True] = [min(values) for values in zip(*rows)]
    return result


def check(optimize, sizes, weights, full, tests, counts):
    counts["instances"] += 1
    answers = evaluate(sizes,weights,full,counts)
    for (k,cache,price,fail) in tests:
        case = (sizes,weights,full,k,cache,price,fail)
        target = {chosen:values[min(cache,sum(weights))]-price*sum(sizes[j] for j in chosen)
                  for (chosen,active),values in answers.items() if active==fail and len(chosen)<=k}
        best = max(target.values())
        score,indices = optimize(*case)
        assert isinstance(indices,tuple) and all(type(j)==int for j in indices), (case,indices)
        assert indices in target, (case,indices)
        assert score == target[indices] == best, (case,score,indices,best,target[indices])
        counts["object_loss" if fail else "cache_only"] += 1


def suite(optimize):
    counts = Counter()
    # Every weakly decreasing size profile, eligible cohorts and erasure
    # budget in this grid. Also test one over-budget value and k > n.
    for n in range(4):
        for sizes in combinations_with_replacement((3,2,1),n):
            for weights in product((0,1,2), repeat=n):
                tests = product(range(n+2),range(sum(weights)+2),(0,1,3),(False,True))
                check(optimize,sizes,weights,4,tests,counts)
    print('Exhaustive',dict(counts),flush=True)
    counts = Counter()
    rng = Random(812638)
    for index in range(600):
        n = rng.randint(4,7)
        full = rng.randint(2,10000)
        if index%13==0:
            full *= 10**24
        sizes = tuple(sorted((rng.randrange(1,full) for _ in range(n)),reverse=True))
        if index%5==0:
            sizes = (sizes[0],)*n
        weights = [0]*n
        for _ in range(rng.randint(1,7)):
            weights[rng.randrange(n)] += 1
        tests = product([rng.randint(0,n+1),n],[0,rng.randint(1,sum(weights)+2)],
                        [0,1,rng.randint(2,7)],(False,True))
        check(optimize,sizes,tuple(weights),full,tests,counts)
    print('Seeded',dict(counts),flush=True)
    # Tied-size objects at distinct bases are independently available.
    score,choice=optimize((4,4),(0,5),10,2,0,1,True)
    assert score==22 and choice==(0,1)
    # Integer arithmetic and large counts need no per-client expansion.
    q=10**25
    score,choice=optimize((4,4),(0,5*q),10,2,q,1,True)
    assert score==24*q-8 and choice==(0,1)
    print('Special cases passed')


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
    from planner import optimize
    suite(optimize)
