# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reproduce The Price of Causal Padding. Run python3 -B padding.py > results.json.

All traces are generated in memory. No files, credentials or external services
are accessed by this program. Privacy distances concern frame lengths only.
"""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import product
from math import lcm
from struct import pack, unpack
import json

from cryptography.hazmat.primitives.ciphers.aead import AESGCM
import numpy as np
from scipy.optimize import linprog


def check(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


def value(knots, x):
    """Concave piecewise affine function with flat final ray."""
    j = bisect_right(knots, x, key=lambda v: v[0])-1
    a, y = knots[j]
    if j == len(knots)-1:
        return y
    b, z = knots[j+1]
    return y + (x-a)*(z-y)/(b-a)


def solve_curve(weights):
    """Exact rational knots for the dual, first light to last light."""
    knots = [(F(0), F(0))]
    for weight in reversed(weights):
        h_knots = [(x+y, x) for x,y in knots]

        def inverse(z):
            v, x = h_knots[-1]
            return x+(z-v) if z >= v else value(h_knots, z)

        points = sorted({a for a,_ in knots} | {inverse(h+weight) for h,_ in h_knots})
        new = []
        for x in points:
            h = x + value(knots, x)
            y = h - inverse(max(F(0), h-weight))
            while len(new) >= 2:
                a,u = new[-2]
                b,v = new[-1]
                left, right = (v-u)*(x-b), (y-v)*(b-a)
                check(left >= right, "concavity")
                if left > right:
                    break
                new.pop()
            new.append((x,y))
        knots = new
    return knots


def optimum(ws, eps):
    return sum(ws) + max((1-eps)*g - eps*a for a,g in solve_curve(ws))


def offline(ws, eps):
    return sum(ws)*(1+max(0,1-2*eps))


def conditional_law(ws, eps):
    """Solve the c.i.d. LP and validate *all* probabilities as rationals."""
    k = len(ws)
    y = np.arange(1 << (k+1))
    bit = np.array([(y>>i)&1 for i in range(k+1)])
    matrix = [np.ones_like(y), bit[k]]
    for i in range(k):
        for u in range(1 << i):
            matrix.append(((y % (1 << i)) == u)*(bit[i]-bit[k]))
    rhs = [1, 1-eps]+[0]*(len(matrix)-2)
    r = linprog((ws @ bit[:k])*bit[k], A_eq=matrix, b_eq=list(map(float,rhs)),
                method="highs")
    check(r.success, r.message)
    q = {j:F(float(p)).limit_denominator(10**7) for j,p in enumerate(r.x) if p>1e-11}
    for a,b in zip(matrix, rhs, strict=True):
        check(sum(int(a[j])*p for j,p in q.items()) == b, "rational LP equality")
    check(all(p>0 for p in q.values()), "positive masses")
    rows = []
    for i in range(k+1):
        d = {j:p for j,p in q.items() if (j>>i)&1}
        d[1<<i] = d.get(1<<i, F(0)) + eps
        rows.append({j:p for j,p in d.items() if p})
    return q, rows


def inspect(ws, eps, q, rows):
    """Validate every prefix law, full row, support and radius exactly."""
    weights = list(ws) + [sum(ws)]
    def cost(y):
        return sum(w*((y>>i)&1) for i,w in enumerate(weights))

    def prefix(row, i):
        d = {}
        for j,p in row.items():
            u = j % (1<<i)
            d[u] = d.get(u,0)+p
        return d

    for i,d in enumerate(rows):
        check(sum(d.values())==1 and all(y&(1<<i) for y in d), "row law")
        check(1-sum(min(p,q.get(y,0)) for y,p in d.items()) <= eps, "TV")
        check(prefix(d,i)==prefix(rows[-1],i),"causality")
    return max(sum(p*cost(y) for y,p in d.items()) for d in rows)


def direct_lp(weights, eps, causal):
    """Unrestricted rows with explicit prefix consistency, no c.i.d. input."""
    n = len(weights)
    masks = range(1<<n)
    price = {y:sum(w*((y>>i)&1) for i,w in enumerate(weights)) for y in masks}
    valid = [[y for y in masks if y&(1<<i)] for i in range(n)]
    keys = [(i,y) for i in range(n) for y in valid[i]]
    offset = 1<<n
    p = {xy:offset+j for j,xy in enumerate(keys)}
    overlap = {xy:j+len(p) for xy,j in p.items()}
    total = offset + 2*len(keys)
    obj = np.zeros(total+1)
    obj[total] = 1
    A,b,E,d = [],[],[],[]

    def constraint(vals, v, equality=False):
        row = np.zeros(total+1)
        for j,a in vals.items():
            row[j] = a
        (E if equality else A).append(row)
        (d if equality else b).append(float(v))

    constraint({y:1 for y in masks},1,True)
    for i, ys in enumerate(valid):
        constraint({p[i,y]:1 for y in ys},1,True)
        constraint({overlap[i,y]:-1 for y in ys},eps-1)
        constraint({p[i,y]:price[y] for y in ys}|{total:-1},0)
        for y in ys:
            constraint({overlap[i,y]:1, p[i,y]:-1},0)
            constraint({overlap[i,y]:1, y:-1},0)
        if causal and 0<i<n-1:
            for u in range(1<<i):
                constraint({p[i,y]:1 for y in ys if y%(1<<i)==u} |
                           {p[n-1,y]:-1 for y in valid[-1] if y%(1<<i)==u},0,True)
    r = linprog(obj,A,b,E,d,method="highs")
    check(r.success, r.message)
    return r.fun


def experiment():
    errors = []
    grid = [F(j,12) for j in range(13)]
    sets = [(1,), (1,1), (2,1), (1,3), (3,1), (1,1,1), (5,3,1),
            (1,2,3), (1,1,1,1), (4,2,3,1), (1,1,1,1,1), (1,3,2,5,4)]
    rows=[]
    for ws in sets:
        k = len(ws)
        c = sum(ws)
        values = []
        for eps in grid:
            ref = offline(ws,eps)
            target = optimum(ws,eps)
            h = max(0, min((k+1)*eps-1,k-(k+1)*eps))
            lower = min(F(w,k-i) for i,w in enumerate(ws))*h
            check(target-ref>=lower and ((target==ref)==(h==0)), "threshold")
            if k == 2:
                check(target-ref==lower, "three-slot formula")
            q, channel = conditional_law(ws,eps)
            check(inspect(ws,eps,q,channel)==target,"attainment")
            for weights,causal,expected in [
                (ws+(c,),False,ref), (ws+(c,),True,target), ((c,)+ws,True,ref)]:
                gap = abs(direct_lp(weights,eps,causal)-float(expected))
                check(gap<1e-7,(weights,eps,gap))
                errors.append(gap)
            values.append(str(target))
        rows.append(dict(light_weights=ws,heavy_weight=c,causal_cost=values,
                         knots=[[str(x),str(y)] for x,y in solve_curve(ws)]))
    return dict(epsilon=[str(e) for e in grid],cases=rows,
                rational_certificates=len(sets)*len(grid),
                full_lp_comparisons=len(errors),lp_absolute_tolerance=1e-7,
                lp_within_tolerance=True)


def frames():
    """Exhaust all equally weighted private tickets and authenticate byte frames."""
    aead = AESGCM(AESGCM.generate_key(bit_length=256))
    seq = 0
    sessions = 0
    table = []

    def exchange(weights, secret, ticket, expanded, online):
        nonlocal seq
        n = len(weights)
        seen = None if online else secret
        costs = []
        visible = 0
        for i,w in enumerate(weights):
            # Payloads arrive one at a time. Only the offline control gets the
            # hot index in advance. Prefixes use the final row until resolved.
            payload = bytes([1+i])*(8+int(i==secret)*256*w)
            if len(payload)>8:
                seen = i
            row = n-1 if seen is None else seen
            emitted = (expanded[row][ticket]>>i)&1
            visible |= emitted<<i
            padded = 8 + emitted*256*w
            check(len(payload)<=padded,"insufficient space")
            plaintext = pack(">H",len(payload))+payload+bytes(padded-len(payload))
            nonce = seq.to_bytes(12,'big')
            seq += 1
            aad = pack(">BB",n,i)
            wire = nonce+aead.encrypt(nonce, plaintext, aad)
            # Reader knows n and i independently. No extra header is sent.
            clear = aead.decrypt(wire[:12],wire[12:],aad)
            count = unpack(">H",clear[:2])[0]
            check(clear[2:2+count]==payload and not any(clear[2+count:]),"round trip")
            check(len(wire)==38+256*w*emitted,"frame length")
            costs.append(len(wire))
        check(visible==expanded[secret][ticket],"online dispatch")
        return sum(costs)

    for ws in [(2,1),(1,1),(1,1,1,1)]:
        k = len(ws)
        c = sum(ws)
        n = k+1
        all_mask = (1<<n)-1
        for eps in [F(0), F(1,10), F(1,3), F(1,2), F(2,3)]:
            for policy in ["causal","offline","heavy_first"]:
                weights = ws+(c,)
                if policy == 'causal':
                    q, dist = conditional_law(ws,eps)
                    expected = optimum(ws,eps)
                else:
                    full = max(0,1-2*eps)
                    half = F(1-full, 2)
                    if policy == "heavy_first":
                        weights = (c,)+ws
                    heavy = 1 if policy == "heavy_first" else 1<<k
                    lights = all_mask-heavy
                    q = {all_mask:full, heavy:half, lights:half}
                    dist = []
                    for i in range(n):
                        a = 1<<i
                        row = {all_mask:full}
                        for y,mass in q.items():
                            if y!=all_mask:
                                u = y if y&a else a
                                row[u] = row.get(u,0)+mass
                        dist.append(row)
                    expected = offline(ws,eps)
                den = lcm(*(p.denominator for d in dist for p in d.values()))
                expanded = []
                for i,d in enumerate(dist):
                    check(1-sum(min(p,q.get(y,0)) for y,p in d.items())<=eps,"TV")
                    check(sum(d.values())==1,"row mass")
                    tickets = [y for y,p in d.items() for _ in range(int(den*p))]
                    tickets.sort(key=lambda y:tuple((y>>j)&1 for j in range(n)))
                    expanded.append(tickets)
                totals = []
                for x in range(n):
                    costs = [exchange(weights,x,j,expanded,policy!="offline") for j in range(den)]
                    sessions += den
                    totals.append(F(sum(costs),den))
                check(max(totals)==38*n+256*expected,"max bytes")
                table.append(dict(weights=weights,eps=str(eps),policy=policy,tickets=den,
                                  mean_bytes_by_input=list(map(str,totals)),worst_mean_bytes=str(max(totals))))
    return dict(unit_bytes=256,payload_baseline=8,count_bytes=2,nonce_bytes=12,tag_bytes=16,
                sessions=sessions,authenticated_roundtrips=seq,measurements=table)


if __name__ == "__main__":
    print(json.dumps(dict(model="One hot position. Metadata observer sees only frame lengths.",
                          optimization=experiment(),serialization=frames()),indent=2))
