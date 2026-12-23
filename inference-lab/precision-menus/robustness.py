# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sensitivity to changing paired passage vectors. Print aggregate costs only.

Accepts the exact public file specified in extract.py, or downloads it if
no filename is given. Requires only the standard library.
"""
import argparse
from itertools import combinations
import json
import extract

BUDGETS = (0, 1, 2, 5)
KEYS = "UCLF"


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def perturbed(neg, zero, pos, budget):
    # For two distinct methods and threshold < 240 a replacement can score +1.
    used = min(neg, budget)
    return pos - neg + 2*used + min(zero, budget-used)


def exhaustive(pattern):
    """Independently delete all index sets of sizes one and two."""
    neg,zero,pos = pattern
    scores = [-1]*neg + [0]*zero + [1]*pos
    n = len(scores)
    for k in (1,2):
        brute = max(sum(v for j,v in enumerate(scores) if j not in dropped)+k
                    for dropped in combinations(range(n),k))
        check(brute==perturbed(*pattern,k), "replacement formula")


def report(raw):
    extract.summarize(raw)  # Verify the pinned byte count, SHA-256 and schema.
    source = json.loads(raw)
    patterns = set()
    families = []
    for m in (3,4):
        worst = [[0]*m for _ in BUDGETS]
        loo = [0]*m
        original = [0]*m
        for adapter in source["names"]:
            counts = [[int(row[3]) for row in source["texts"][adapter+"|"+method]]
                      for method in extract.METHODS[:m]]
            for t in range(241):
                fails = [[int(v>t) for v in vals] for vals in counts]
                totals = list(map(sum,fails))
                for i in range(m):
                    original[i] = max(original[i], totals[i]-min(totals))
                # Recompute the reference minimum on each genuine 51-passage sample.
                for p in range(52):
                    left = [total-row[p] for total,row in zip(totals,fails)]
                    best = min(left)
                    for i in range(m):
                        loo[i] = max(loo[i], left[i]-best)
                if t==240:
                    check(max(totals)==0,"final threshold")
                    continue
                for i in range(m):
                    for j in range(m):
                        if i==j:
                            continue
                        changes = [x-y for x,y in zip(fails[i],fails[j])]
                        pattern = tuple(changes.count(v) for v in (-1,0,1))
                        if pattern not in patterns:
                            exhaustive(pattern)
                            patterns.add(pattern)
                        for r,b in enumerate(BUDGETS):
                            cost = perturbed(*pattern,b)
                            check(0<=cost-sum(changes)<=2*b and cost<=52,"local bound")
                            worst[r][i] = max(worst[r][i],cost)
        check(worst[0]==original,"unperturbed reference")
        check(all(abs(x-y)<=1 for x,y in zip(original,loo)), "one deletion")
        for r,b in enumerate(BUDGETS):
            for i in range(m):
                check(original[i]<=worst[r][i]<=original[i]+2*b,"aggregate bound")
                if r:
                    check(worst[r][i]>=worst[r-1][i], "budget ordering")
        families.append(dict(methods=KEYS[:m], maximum_extra_failures_by_method={
            str(b):dict(zip(KEYS[:m],values)) for b,values in zip(BUDGETS,worst)},
            maximum_leave_one_out_by_method=dict(zip(KEYS[:m],loo))))
    return dict(sha256_original=extract.DIGEST, adapters=5, cutoffs=241, passages=52,
                distinct_contingency_patterns=len(patterns),
                deletion_sets_checked=len(patterns)*(52+52*51//2),
                families=families)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file",nargs="?",help="Pinned results.json. Omit to download.")
    print(json.dumps(report(extract.read(parser.parse_args().file)),indent=2))
