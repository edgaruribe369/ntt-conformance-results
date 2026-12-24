# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive independent checks of capacitated Hall orientation theorem."""
from itertools import combinations, product
from random import Random
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from rounding import orient_with_limits


def all_sets(n):
    return tuple(frozenset(i for i in range(n) if mask>>i&1) for mask in range(1<<n))


def hall(edges, c, subsets):
    return all(sum(u in S and v in S for u,v in edges)<=sum(c[i] for i in S) for S in subsets)


def brute(edges,c):
    for binary in product((0,1),repeat=len(edges)):
        heads=tuple(edge[flag] for edge,flag in zip(edges,binary))
        counts=tuple(heads.count(i) for i in range(len(c)))
        if all(d<=k for d,k in zip(counts,c)):
            return tuple((edge[1-flag],edge[flag]) for edge,flag in zip(edges,binary)),counts
    return None


def check_case(edges,c,sets):
    exists=hall(edges,c,sets)
    witness=brute(edges,c)
    assert exists==(witness is not None)
    try:
        production=orient_with_limits(edges,c)
    except ValueError:
        production=None
    assert (production is not None)==exists
    if production is not None:
        assert set(production)==set(edges)
        for edge,oriented in production.items():
            assert tuple(sorted(oriented))==edge
        assert all(sum(e[1]==i for e in production.values())<=cap for i,cap in enumerate(c))
    if not exists:
        return False
    orientation,counts=witness
    assert tuple(tuple(sorted(e)) for e in orientation)==edges
    for S in sets:
        incoming=sum(i not in S and j in S for i,j in orientation)
        internal=sum(i in S and j in S for i,j in edges)
        assert incoming==sum(counts[i] for i in S)-internal
        universal=max(0,sum(c[i] for i in S)-internal-1)
        assert max(0,incoming-1)<=universal
    return True


def main():
    cases=feasible=0
    for n in range(1,5):
        possible=tuple(combinations(range(n),2))
        sets=all_sets(n)
        for decisions in product((0,1),repeat=len(possible)):
            edges=tuple(e for take,e in zip(decisions,possible) if take)
            for c in product((1,2,3),repeat=n):
                feasible+=check_case(edges,c,sets)
                cases+=1
    rng=Random(17175)
    for n in (5,6):
        possible=tuple(combinations(range(n),2))
        sets=all_sets(n)
        for rep in range(200):
            edges=tuple(e for e in possible if rng.random() < rng.random())
            c=tuple(rng.randrange(1,4) for _ in range(n))
            feasible+=check_case(edges,c,sets)
            cases+=1
    # Local Hall failure even when total global capacity exceeds edge count.
    edges=tuple(combinations(range(4),2))
    assert len(edges)<=sum([1]*6) and not hall(edges,[1]*6,all_sets(6))
    print("independent Hall vs brute orientation controls",cases,"feasible",feasible)
    print("all feasible witnesses satisfy every membership incoming-cut identity and opening bound")
    print("release capacitated orientation matches all Hall and exhaustive decisions")


if __name__=="__main__":
    main()
