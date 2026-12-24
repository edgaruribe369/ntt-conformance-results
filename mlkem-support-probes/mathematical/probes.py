# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Public finite-field conformance: common exact probes under explicit support promises.

Field is F_q with prime q; no cryptographic secrets or target-system probing.
"""
from __future__ import annotations
from collections import defaultdict
from math import isqrt

def validate_prime(q):
    if not isinstance(q,int) or q<2 or any(q%i==0 for i in range(2,isqrt(q)+1)):
        raise ValueError("q must be prime")

def normalize(supports,n):
    if n<0:
        raise ValueError("negative variable count")
    result=[]
    for support in supports:
        s=tuple(tuple(e) for e in support)
        if len(set(s)) != len(s) or any(len(e)!=n or any(not isinstance(a,int) or a<0 for a in e) for e in s):
            raise ValueError("support must list distinct nonnegative exponent vectors")
        result.append(s)
    return tuple(result)

def row(support,x,q):
    values=[]
    for alpha in support:
        t=1
        for a,z in zip(alpha,x):
            if a: t=t*pow(z,a,q)%q
        values.append(t)
    return values

def echelon(A,n,q):
    """Return modular reduced row-echelon matrix and pivot columns."""
    M=[[v%q for v in r] for r in A]
    if any(len(r)!=n for r in M):
        raise ValueError("row width")
    pivots=[]
    for k in range(n):
        j=len(pivots)
        h=next((i for i in range(j,len(M)) if M[i][k]),None)
        if h is None: continue
        M[j],M[h]=M[h],M[j]
        u=pow(M[j][k],-1,q)
        M[j]=[v*u%q for v in M[j]]
        for i,r in enumerate(M):
            if i!=j and r[k]:
                a=r[k]
                M[i]=[(v-a*w)%q for v,w in zip(r,M[j])]
        pivots.append(k)
        if len(pivots)==len(M): break
    return M,pivots

def null_vector(A,n,q):
    R,p=echelon(A,n,q)
    if len(p)==n: return None
    free=next(j for j in range(n) if j not in p)
    v=[0]*n; v[free]=1
    for i,j in enumerate(p): v[j]=-R[i][free]%q
    return v

def restrict(poly,z,q):
    # Each exponent vector starts at current coordinate.
    out=defaultdict(int)
    for e,c in poly.items():
        out[e[1:]]=(out[e[1:]]+c*pow(z,e[0],q))%q
    return {e:c for e,c in out.items() if c}

def degree_bound(supports,n):
    return tuple(sum(max((a[j] for a in s),default=0) for s in supports) for j in range(n))

def common_probes(supports,n,q):
    """Construct D probes with q exceeding summed coordinate degree bounds.

    Refuses the sufficient-guarantee boundary; use certify_rank to check a
    separately supplied design even when this bound is not met.
    """
    validate_prime(q)
    supports=normalize(supports,n)
    B=degree_bound(supports,n)
    if any(b>=q for b in B):
        raise ValueError("field-size sufficient condition not met")
    matrices=[[] for s in supports]
    D=max(map(len,supports),default=0); probes=[]
    for _ in range(D):
        polys=[]
        for s,A in zip(supports,matrices):
            c=null_vector(A,len(s),q)
            if c is not None:
                polys.append({a:v for a,v in zip(s,c) if v})
        point=[]
        for j in range(n):
            for z in range(B[j]+1):
                nxt=[restrict(p,z,q) for p in polys]
                if all(nxt):
                    point.append(z); polys=nxt; break
            else:
                raise AssertionError("rank augmentation theorem violated")
        x=tuple(point)
        probes.append(x)
        for s,A in zip(supports,matrices):
            A.append(row(s,x,q))
    assert all(len(echelon(A,len(s),q)[1])==len(s) for s,A in zip(supports,matrices))
    return tuple(probes)

def certify_rank(supports,points,n,q):
    validate_prime(q)
    supports=normalize(supports,n)
    points=list(points)
    if any(len(p)!=n or any(not isinstance(x,int) or not 0<=x<q for x in p) for p in points):
        raise ValueError("points must be field-coordinate tuples")
    return tuple(len(echelon([row(s,p,q) for p in points],len(s),q)[1]) for s in supports)

def syntactic_support(circuit,n,cap=100000):
    """Upper-bound monomial support per gate in an exact field-arithmetic IR.

    Gates: ('var', coordinate), ('const', value), ('add'/'sub'/'mul', i,j).
    Arguments index earlier gates. Constants over-approximate to {1}; union
    at addition/subtraction ignores cancellation; product uses Minkowski sum.
    Raises on unsupported operations or excessive distinct monomials.
    This verifies only the supplied IR, not executable equivalence.
    """
    S=[]
    for gate in circuit:
        op,*args=gate
        if op=='var' and len(args)==1 and isinstance(args[0],int) and 0<=args[0]<n:
            s={tuple(1 if i==args[0] else 0 for i in range(n))}
        elif op=='const' and len(args)==1 and isinstance(args[0],int):
            s={(0,)*n}
        elif op in ('add','sub','mul') and len(args)==2 and all(isinstance(i,int) and 0<=i<len(S) for i in args):
            A,B=(S[i] for i in args)
            if op=='mul':
                s=set()
                for a in A:
                    for b in B:
                        s.add(tuple(x+y for x,y in zip(a,b)))
                        if len(s)>cap: raise ValueError("support bound exceeded")
            else: s=A|B
        else: raise ValueError("unsupported gate or index")
        if len(s)>cap: raise ValueError("support bound exceeded")
        S.append(s)
    return tuple(frozenset(s) for s in S)
