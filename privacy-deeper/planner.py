# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact formulation for finite, isolated-observer certificate selection.

All cryptographic eligibility is provided externally. This code is offline
optimization, and does not perform certificate negotiation or network I/O.
The LP is solved numerically, then optionally certified in rational arithmetic.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_array

F = Fraction


class LP:
    """Sparse nonnegative LP with exact original coefficients."""

    def __init__(self):
        self.c = []
        self.eq = []
        self.ub = []

    def variable(self, cost=0):
        j = len(self.c)
        self.c.append(F(cost))
        return j

    def row(self, coeffs, rhs=0, equality=False):
        merged = defaultdict(F)
        for index, coef in coeffs:
            merged[index] += F(coef)
        terms = tuple((j, v) for j, v in sorted(merged.items()) if v)
        (self.eq if equality else self.ub).append((terms, F(rhs)))

    def _matrix(self, rows):
        i, j, v = [], [], []
        for row, (terms, _) in enumerate(rows):
            for col, a in terms:
                i.append(row)
                j.append(col)
                v.append(float(a))
        mat = coo_array((v, (np.array(i, dtype=np.int32), np.array(j, dtype=np.int32))),
                        shape=(len(rows), len(self.c))).tocsc()
        return mat, np.array([float(rhs) for _, rhs in rows])

    def solve(self, certify=True):
        ub, b = self._matrix(self.ub)
        eq, d = self._matrix(self.eq)
        result = linprog(np.array(list(map(float, self.c))),
                         A_ub=ub, b_ub=b, A_eq=eq, b_eq=d,
                         bounds=(0, None), method="highs")
        if not result.success:
            raise RuntimeError(result.message)
        out = {"score": -float(result.fun), "vars": len(self.c),
               "eq": len(self.eq), "ub": len(self.ub), "exact": None,
               "primal": None}
        if certify:
            for den in (10**3, 10**6, 10**9):
                p = [F(float(x)).limit_denominator(den) for x in result.x]
                ye = [F(float(y)).limit_denominator(den) for y in result.eqlin.marginals]
                yu = [F(float(y)).limit_denominator(den) for y in result.ineqlin.marginals]
                if self.check(p, ye, yu):
                    out["certificate"] = "rational primal-dual"
                    out["exact"] = str(-sum(c * x for c, x in zip(self.c, p)))
                    out["primal"] = p
                    break
        return out

    def check(self, p, ye, yu):
        """Exact primal feasibility, dual feasibility, and strong-dual equality."""
        if (len(p) != len(self.c) or len(ye) != len(self.eq) or
                len(yu) != len(self.ub) or any(x < 0 for x in p) or
                any(y > 0 for y in yu)):
            return False
        residual = [-c for c in self.c]
        dual_value = F(0)
        for rows, yvec, equality in ((self.eq, ye, True), (self.ub, yu, False)):
            for (terms, rhs), y in zip(rows, yvec):
                value = sum((a * p[j] for j, a in terms), F(0))
                if (equality and value != rhs) or (not equality and value > rhs):
                    return False
                if y:
                    dual_value += y * rhs
                    for j, a in terms:
                        residual[j] += y * a
        return all(x <= 0 for x in residual) and dual_value == sum(
            (c * p[j] for j, c in enumerate(self.c)), F(0))


def windows(h, w):
    if not 1 <= w <= h:
        raise ValueError("window width outside horizon")
    return tuple(tuple(range(t, t + w)) for t in range(h - w + 1))


def validate(n, services, scopes, budget, multiplier):
    if n < 1 or not services or not scopes or budget < 0 or F(multiplier) < 1:
        raise ValueError("invalid problem")
    for service in services:
        if not service or any(not (0 <= mask < 1 << n) or not isinstance(price, int)
                              or price < 0 for mask, price in service):
            raise ValueError("invalid service")
    for scope in scopes:
        if (not scope or tuple(sorted(set(scope))) != tuple(scope) or
                scope[0] < 0 or scope[-1] >= len(services)):
            raise ValueError("invalid scope")


def prune(services):
    """Public label map to an eligible-support superset of no greater price."""
    reduced = []
    for service in services:
        ordered = sorted(set(service), key=lambda x: (x[1], -x[0].bit_count(), x[0]))
        kept = []
        for m, c in ordered:
            if not any((m & other) == m and price <= c for other, price in kept):
                kept.append((m, c))
        reduced.append(kept)
    return reduced


def privacy(lp, marginals, n, multiplier):
    """All-pairs bound via one minimum-column variable per observed event."""
    outcomes = sorted({event for _, event in marginals})
    for event in outcomes:
        b = lp.variable()
        for i in range(n):
            terms = marginals.get((i, event), ())
            lp.row([(b, 1)] + [(v, -1) for v in terms])
            lp.row([(b, -F(multiplier))] + [(v, 1) for v in terms])


def make_graph(services, scopes, budget):
    """Layered resource automaton. Every path has allowed cost."""
    width = max(s[-1] - s[0] + 1 for s in scopes)
    ends = defaultdict(list)
    for sid, scope in enumerate(scopes):
        ends[scope[-1]].append((sid, scope))
    suffix = [0] * (len(services) + 1)
    for t in range(len(services) - 1, -1, -1):
        suffix[t] = min(c for _, c in services[t]) + suffix[t + 1]
    unrestricted = budget >= sum(max(c for _, c in s) for s in services)
    layers = [{((), 0)}]
    edges = []
    for t, service in enumerate(services):
        nxt, stage = set(), []
        for state in sorted(layers[-1]):
            prior, spent = state
            for j, (mask, cost) in enumerate(service):
                newcost = 0 if unrestricted else spent + cost
                if not unrestricted and newcost + suffix[t + 1] > budget:
                    continue
                labels = prior + (j,)
                begin = t + 1 - len(labels)
                target = (labels[-(width-1):] if width > 1 else (), newcost)
                obs = tuple((sid, tuple(labels[u - begin] for u in scope))
                            for sid, scope in ends.get(t, ()))
                stage.append((state, target, mask, obs, j))
                nxt.add(target)
        edges.append(stage)
        layers.append(nxt)
    return layers, edges


def zero_witness(n, services, budget):
    """A profile without a complete eligible plan proves zero worst-case success."""
    for i in range(n):
        total = 0
        for service in services:
            eligible = [c for m,c in service if (m >> i) & 1]
            if not eligible:
                total = budget+1
                break
            total += min(eligible)
        if total > budget:
            return i
    return None


def flow(n, services, scopes, budget, multiplier=4, certify=True, return_mechanism=False):
    """Two colored nonnegative flows; success color traverses eligible edges only."""
    validate(n, services, scopes, budget, multiplier)
    layers, edges = make_graph(services, scopes, budget)
    lp = LP()
    score = lp.variable(cost=-1)
    marginals = defaultdict(list)
    paths_index = []
    for i in range(n):
        abort = lp.variable()
        record = [abort,[],[]]
        paths_index.append(record)
        for sid in range(len(scopes)):
            marginals[i, (sid, (-1,))].append(abort)
        root = [(abort, 1)]
        good = []
        for color in (0, 1):
            prev = {}
            for t, stage in enumerate(edges):
                outbound = defaultdict(list)
                inbound = defaultdict(list)
                arc_ids = []
                record[color+1].append(arc_ids)
                for state, target, mask, obs, label in stage:
                    if color and not (mask >> i) & 1:
                        continue
                    edge = lp.variable()
                    arc_ids.append((state,target,label,edge))
                    outbound[state].append(edge)
                    inbound[target].append(edge)
                    for event in obs:
                        marginals[i, event].append(edge)
                if t:
                    for state in sorted(set(prev) | set(outbound)):
                        lp.row([(v, 1) for v in outbound[state]] +
                               [(v, -1) for v in prev.get(state, ())], equality=True)
                else:
                    root.extend((v, 1) for vs in outbound.values() for v in vs)
                    if color:
                        good.extend((v, -1) for vs in outbound.values() for v in vs)
                prev = inbound
        lp.row(root, 1, equality=True)
        lp.row([(score, 1)] + good)
    privacy(lp, marginals, n, multiplier)
    out = lp.solve(certify)
    primal = out.pop("primal")
    if return_mechanism:
        if primal is not None:
            out["mechanism"] = path_decompose(paths_index, primal)
        elif zero_witness(n, services, budget) is not None:
            out["mechanism"] = [[(None,"1")] for _ in range(n)]
        else:
            raise RuntimeError("exact feasible mechanism not reconstructed")
    if certify and out["exact"] is None and out["score"]==0:
        i=zero_witness(n,services,budget)
        if i is not None:
            out["exact"]="0";out["certificate"]=f"infeasible eligible plan for profile {i}; abort feasible"
    out.update(states=sum(map(len, layers)), transitions=sum(map(len, edges)),
               observation_events=len({event for _, event in marginals}))
    return out


def path_decompose(records, p):
    """Extract exact sparse distributions on complete plans, not success flags."""
    answer = []
    for abort, *colors in records:
        law = defaultdict(F)
        if p[abort]:
            law[None] = p[abort]
        for stages in colors:
            remaining = {v:p[v] for stage in stages for _,_,_,v in stage if p[v]}
            by_source = [defaultdict(list) for _ in stages]
            for t,stage in enumerate(stages):
                for source,target,label,v in stage:
                    if v in remaining:
                        by_source[t][source].append((target,label,v))
            while any(remaining.get(v,0)>0 for _,_,_,v in stages[0]):
                path=[];ids=[];state=((),0)
                for t in range(len(stages)):
                    state,label,v=next((target,label,v) for target,label,v in by_source[t][state] if remaining.get(v,0)>0)
                    path.append(label);ids.append(v)
                mass=min(remaining[v] for v in ids)
                for v in ids:
                    remaining[v]-=mass
                law[tuple(path)]+=mass
            assert not any(remaining.values())
        assert sum(law.values())==1
        answer.append([(plan,str(mass)) for plan,mass in law.items() if mass])
    return answer


def direct(n, services, scopes, budget, multiplier=4, certify=True):
    """Independent explicit plan LP with one variable per profile and plan."""
    validate(n, services, scopes, budget, multiplier)
    plans = []
    for plan in product(*(range(len(s)) for s in services)):
        c = sum(services[t][j][1] for t, j in enumerate(plan))
        if c > budget:
            continue
        mask = (1 << n) - 1
        for t, j in enumerate(plan):
            mask &= services[t][j][0]
        plans.append((plan, mask))
    lp = LP()
    score = lp.variable(-1)
    marginals = defaultdict(list)
    for i in range(n):
        total, eligible = [], []
        for plan, mask in [(None, 0)] + plans:
            v = lp.variable()
            total.append((v, 1))
            if mask >> i & 1:
                eligible.append((v, -1))
            for sid, scope in enumerate(scopes):
                obs = (-1,) if plan is None else tuple(plan[t] for t in scope)
                marginals[i, (sid, obs)].append(v)
        lp.row(total, 1, equality=True)
        lp.row([(score, 1)] + eligible)
    privacy(lp, marginals, n, multiplier)
    out = lp.solve(certify)
    out.pop("primal")
    if certify and out["exact"] is None and out["score"]==0:
        i=zero_witness(n,services,budget)
        if i is not None:
            out["exact"]="0";out["certificate"]=f"infeasible eligible plan for profile {i}; abort feasible"
    out["plans"] = len(plans)
    return out


def full_cover(n, services, budget, multiplier=4):
    """Exact original joint privacy frontier after cost-intersection compilation."""
    validate(n, services, (tuple(range(len(services))),), budget, multiplier)
    states = {(1 << n) - 1: 0}
    for service in services:
        nxt = {}
        for m, c in states.items():
            for mask, price in service:
                u, v = m & mask, c + price
                if v <= budget:
                    nxt[u] = min(nxt.get(u, budget + 1), v)
        states = nxt
    columns = sorted(m for m in states if m and not any(m != u and m & u == m for u in states))
    if any(not any((m >> i) & 1 for m in columns) for i in range(n)):
        return {"score": 0.0, "exact": "0", "maximal_supports": len(columns)}
    lp = LP()
    for _ in columns:
        lp.variable(1)
    for i in range(n):
        lp.row([(j, -1) for j, m in enumerate(columns) if m >> i & 1], -1)
    r = lp.solve()
    tau = -r["score"]
    value = float(multiplier) / (float(multiplier) + tau - 1)
    exact = None if r["exact"] is None else str(F(multiplier)/(F(multiplier)-F(r["exact"])-1))
    return dict(score=value, exact=exact, maximal_supports=len(columns))


def exchangeable(h, w, multiplier=1):
    """Exact orbit LP for a full binary profile hypercube and all w-subset views."""
    if not 1 <= w <= h or F(multiplier) < 1:
        raise ValueError("invalid symmetric problem")
    lp = LP()
    for k in range(h + 1):
        lp.variable(-int(k == 0))
    lp.row([(k, 1) for k in range(h + 1)], 1, equality=True)

    def choose(a, b):
        return comb(a, b) if 0 <= b <= a else 0

    types = [[F(choose(h - w, k - j), comb(h, k)) for k in range(h + 1)]
             for j in range(w + 1)]
    for j in range(w + 1):
        for l in range(w + 1):
            if j != l:
                lp.row([(k, types[j][k] - F(multiplier)*types[l][k])
                        for k in range(h + 1)])
    result = lp.solve()
    p = result.pop("primal")
    result["weight_distribution"] = None if p is None else [[k, str(x)] for k, x in enumerate(p) if x]
    return result
