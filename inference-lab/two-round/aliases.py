# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reproduce the alias arity boundary with finite exact checks.

Head h is a dictionary from class names to strictly positive joint masses.
The per-head total is known at the root. The dictionary entries become
known on querying h. Counterfactual rows range over the closed simplex at
their known total mass. All tests require a strictly certified winner.
The feasible certificates in this file are evaluated offline.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def subsets(n):
    for size in range(n+1):
        for s in combinations(range(n), size):
            yield frozenset(s)


def cert(heads, c, selected):
    """Exact lower-winner versus upper-rivals test on disjoint terminals."""
    lo = 0
    hi = Counter()
    for i, row in enumerate(heads):
        if i in selected:
            lo += row.get(c, 0)
            hi.update(row)
        else:
            mass = sum(row.values())
            if len(row)==1 and c in row:
                lo += mass
            hi.update(dict.fromkeys(row, mass))
    return all(lo > u for label, u in hi.items() if label != c)


def literal(heads, c, selected):
    """Enumerate the vertices of the Cartesian product of unseen simplexes."""
    known = Counter()
    choices = []
    for i, row in enumerate(heads):
        if i in selected:
            known.update(row)
        else:
            choices.append([(j, sum(row.values())) for j in row])
    for assignment in product(*choices):
        totals = known.copy()
        for j, mass in assignment:
            totals[j] += mass
        if any(totals[c] <= mass for j, mass in totals.items() if j!=c):
            return False
    return True


def ternary(graph, n):
    """Multiply all masses by twelve to remove denominators."""
    rows = [{"winner":18, "small_a":3, "small_b":3}]
    for vertex in range(n):
        names = [f"e{u}:{v}" for u,v in graph if vertex in (u,v)]
        check(len(names)<=3, "degree")
        names.extend(f"private{vertex}:{r}" for r in range(3-len(names)))
        rows.append(dict.fromkeys(names, 4))
    return rows


def reduction():
    reports = []
    for n in range(1,6):
        pairs = list(combinations(range(n), 2))
        gcount = qcount = lcount = 0
        sizes = Counter()
        for mask in subsets(len(pairs)):
            graph = [pairs[i] for i in mask]
            if max(Counter(v for edge in graph for v in edge).values(),default=0)>3:
                continue
            heads = ternary(graph,n)
            gcount += 1
            check(all(len(h)==3 for h in heads), "ternary")
            check(max(Counter(j for h in heads for j in h).values())<=2, "aliases")
            best = n+2
            for q in subsets(n+1):
                qcount += 1
                got = cert(heads,"winner",q)
                expected = 0 in q and all(u+1 in q or v+1 in q for u,v in graph)
                check(got == expected, (n, graph, q))
                if n<=3:
                    check(got == literal(heads,"winner",q), "literal")
                    lcount += 1
                if got:
                    best=min(best,len(q))
            sizes[best]+=1
        reports.append(dict(vertices=n, graphs=gcount, query_subsets=qcount,
                            literal_tests=lcount, certificate_sizes=dict(sorted(sizes.items()))))
    return reports


def small_cover(edges, mandatory):
    """Exact vertex cover in maximum-degree-two components."""
    g = {}
    for a,b in edges:
        if a in mandatory or b in mandatory:
            continue
        g.setdefault(a,set()).add(b)
        g.setdefault(b,set()).add(a)
    check(all(len(t)<=2 for t in g.values()), "not a path or cycle")
    # A path with n vertices costs floor(n/2), a cycle costs ceil(n/2).
    answer = len(mandatory)
    visited = set()
    for v in g:
        if v in visited:
            continue
        todo,seen = [v],set()
        cycle = True
        while todo:
            u = todo.pop()
            if u in seen:
                continue
            seen.add(u)
            cycle &= len(g[u])==2
            todo.extend(g[u]-seen)
        visited.update(seen)
        answer += (len(seen)+int(cycle))//2
    return answer


def binary_opt(heads,c):
    """Smallest offline certificate for two labels/head and <=2 heads/label."""
    origins = {}
    for i,h in enumerate(heads):
        check(len(h)==2, "binary")
        for j in h:
            origins.setdefault(j,[]).append(i)
    check(all(len(b)<=2 for b in origins.values()), "multiplicity")
    owners = origins[c]
    best = len(heads)+1
    for bits in product((0,1), repeat=len(owners)):
        picked = {i for i,b in zip(owners,bits) if b}
        score = sum(heads[i][c] for i in picked)
        force,edges = set(),set()
        for j,sources in origins.items():
            if j==c:
                continue
            free = [i for i in sources if i not in owners]
            upper = sum(heads[i][j] if i in picked else sum(heads[i].values())
                        for i in sources)
            if upper < score:
                continue
            gains = {i:sum(heads[i].values())-heads[i][j] for i in free}
            if upper - sum(gains.values()) >= score:
                break
            single = {i for i in free if upper-gains[i]<score}
            if len(single)==2:
                edges.add(tuple(sorted(single)))
            elif single:
                force.update(single)
            else:
                force.update(free)
        else:
            best = min(best,len(picked)+small_cover(edges,force))
    return best


def binary_check():
    """Enumerate masses on paths and cycles. Include parallel two-head case."""
    reports = []
    for n in range(2,8):
        checked = ties = 0
        for cycle in [False,True]:
            for values in product((1,2,3), repeat=n):
                heads = [{i:v, (i+1)%n if cycle else i+1:4-v}
                         for i,v in enumerate(values)]
                total = Counter()
                for h in heads:
                    total.update(h)
                c = max(total,key=total.get)
                if list(total.values()).count(total[c])>1:
                    ties += 1
                    continue
                want = next(len(s) for s in subsets(n) if cert(heads,c,s))
                got = binary_opt(heads,c)
                check(want==got,(n,cycle,values,want,got))
                checked += 1
        reports.append(dict(heads=n,unique_winners=checked,tied_cases_excluded=ties))
    return reports


def binary_many():
    """A separate check with no bound on multiplicity, binary rows only."""
    n, k = 6, 3
    values = (1,2,4,8,16,32)
    targets = range(1,64)
    count=hit=0
    for target in targets:
        d = [k*b-target for b in values]
        gamma = F(1,4*(1+sum(abs(v) for v in d)))
        threshold = n - F(k,2) + gamma/2
        heads = [{"winner":threshold, "small":threshold/2}]
        heads += [{"a":F(1,2)+gamma*v, "b":F(1,2)-gamma*v} for v in d]
        for q in subsets(n+1):
            if len(q)>k+1:
                continue
            got = cert(heads,'winner',q)
            want = (0 in q and len(q)==k+1 and
                    sum(values[i-1] for i in q if i)>0 and
                    sum(values[i-1] for i in q if i)==target)
            check(got==want,(target,q))
            count += 1
            hit += int(got)
    return dict(targets=len(targets),query_subsets=count,certifying_subsets=hit)


if __name__ == "__main__":
    print(json.dumps(dict(
        scope="Unnormalized exact joint masses. Unknown rows are closed simplexes.",
        ternary_reduction=reduction(),
        binary_bounded=binary_check(),
        binary_unbounded=binary_many()),indent=2))
