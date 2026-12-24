"""Recover a 5 x 5 test count table from labeled rectangle sums.

The erasure contract requires a completed campaign, a known per-route bound,
correct surviving readings, and null at each erased position. No live keys or
other cryptographic inputs are accepted. Python 3.11+, standard library.
"""
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import argparse
import json

# Bit j selects index j. Position 0 is the first API on either axis.
MASKS = (
    (1,31),(2,31),(4,31),(8,31),(16,31),(31,1),(31,2),(31,4),(31,8),
    (3,26),(9,13),(20,18),(20,25),(24,16),(14,7),(22,10),(18,17),
    (25,17),(19,28),(16,12),(26,25),(10,3),(12,22),(17,19),(10,21),
    (25,20),(12,7),(5,2))
M = tuple(tuple(((a >> i) & 1)*((b >> j) & 1) for i in range(5)
                for j in range(5)) for a,b in MASKS)
SCHEMA = 'interop-5x5-v1'


def dot(x,y):
    return sum(u*v for u,v in zip(x,y,strict=True))


def matvec(matrix,x):
    return tuple(dot(row,x) for row in matrix)


def rows(x):
    return [list(x[i:i+5]) for i in range(0,25,5)]


def encode(table,bound):
    if type(bound)!=int or bound<1:
        raise ValueError('bound must be a positive integer')
    if not isinstance(table,(list,tuple)) or len(table)!=5 or any(
            not isinstance(r,(list,tuple)) or len(r)!=5 for r in table):
        raise ValueError('need a five by five array in writer-major order')
    x=tuple(u for r in table for u in r)
    if any(type(u)!=int or not 0<=u<=bound for u in x):
        raise ValueError('invalid cell count')
    return dict(schema=SCHEMA,bound=bound,readings=list(matvec(M,x)))


def transform():
    """Invert the first 25 rows, then construct an integer parity check."""
    n=25
    a=[list(map(Q,r))+[Q(i==j) for j in range(n)] for i,r in enumerate(M[:n])]
    determinant=Q(1)
    for j in range(n):
        k=next(k for k in range(j,n) if a[k][j])
        if k!=j:
            a[j],a[k]=a[k],a[j]
            determinant*=-1
        pivot=a[j][j]
        determinant*=pivot
        a[j]=[v/pivot for v in a[j]]
        for i in range(n):
            if i!=j and (f:=a[i][j]):
                a[i]=[v-f*z for v,z in zip(a[i],a[j])]
    D=abs(int(determinant))
    T=tuple(tuple(int(D*v) for v in r[n:]) for r in a)
    H=tuple(tuple(-dot(row,c) for c in zip(*T))+tuple(D*int(i==j)
            for j in range(3)) for i,row in enumerate(M[n:]))
    if any(matvec(T,c)!=tuple(D*int(i==j) for i in range(n))
           for j,c in enumerate(zip(*M[:n]))):
        raise ArithmeticError('inverse certificate failed')
    if any(any(matvec(H,c)) for c in zip(*M)):
        raise ArithmeticError('check identity failed')
    return D,T,H


D,T,H=transform()
C=tuple(zip(*H))
SPARSE=tuple(tuple((j,a) for j,a in enumerate(r) if a) for r in T)


def det(a,b,c):
    x,y,z=a
    d,e,f=b
    g,h,i=c
    return x*(e*i-f*h)-y*(d*i-f*g)+z*(d*h-e*g)


def complete_three(y,missing):
    """Return a common positive denominator and integer numerators for x.

    If fewer than three readings are lost, mask additional good readings
    temporarily. The caller must compare all received readings afterwards.
    """
    holes=tuple(missing)+tuple(i for i in range(28) if i not in missing)[:3-len(missing)]
    a,b,c=(C[i] for i in holes)
    den=det(a,b,c)
    if not den:
        raise ArithmeticError('singular erasure pattern')
    v=[0 if i in holes else z for i,z in enumerate(y)]
    rhs=tuple(-z for z in matvec(H,v))
    out=[z*den for z in v]
    for i,z in zip(holes,(det(rhs,b,c),det(a,rhs,c),det(a,b,rhs))):
        out[i]=z
    x=tuple(sum(out[j]*w for j,w in row) for row in SPARSE)
    return (D*den,x) if den>0 else (-D*den,tuple(-z for z in x))


def primitive(holes):
    """Primitive integer direction in the kernel of any 24 surviving sums."""
    if len(holes)!=4 or len(set(holes))!=4:
        raise ValueError('four distinct erased indices required')
    cols=[C[i] for i in holes]
    cof=[(-1)**j*det(*(cols[:j]+cols[j+1:])) for j in range(4)]
    v=tuple(sum(r[k]*w for k,w in zip(holes,cof) if k<25) for r in T)
    g=gcd(*v)
    if next(z for z in v if z)<0:
        g=-g
    return tuple(z//g for z in v)


def bezout(v):
    """A sparse integer functional with value 1 at primitive vector v."""
    out={}
    a=0
    for i,z in enumerate(v):
        if not z:
            continue
        b=abs(z)
        s,t,u,w=1,0,0,1
        while b:
            q,a,b=a//b,b,a%b
            s,t=t,s-q*t
            u,w=w,u-q*w
        out={k:e*s for k,e in out.items() if e*s}
        out[i]=u*(1 if z>0 else -1)
        if a==1:
            return out
    raise ArithmeticError('nonprimitive direction')


def increments(x,cap):
    for i in range(0,25,5):
        v=(0,*x[i:i+5],cap)
        yield tuple(b-a for a,b in zip(v,v[1:]))


def interval(x,v,bound,ordered=False):
    """Every integral t satisfying the requested box or cumulative constraints."""
    lo=hi=None
    if ordered:
        x=tuple(a for r in increments(x,bound) for a in r)
        v=tuple(a for r in increments(v,0) for a in r)
    for a,b in zip(x,v,strict=True):
        if b<0:
            a,b=bound-a,-b
        if b:
            lower,upper=-(a//b),(bound-a)//b
            lo=lower if lo is None else max(lo,lower)
            hi=upper if hi is None else min(hi,upper)
        elif not 0<=a<=bound:
            return 1,0
    return lo,hi


def candidate(y,bound,ordered):
    holes=tuple(i for i,z in enumerate(y) if z is None)
    if len(holes)>4:
        return {'status':'insufficient','lost':len(holes)}
    work=list(y)
    if len(holes)==4:
        work[holes[3]]=0
    den,a=complete_three(work,holes[:3])
    if len(holes)==4:
        v=primitive(holes)
        offset=sum(w*a[j] for j,w in bezout(v).items())
        a=tuple(z-offset*b for z,b in zip(a,v))
    if any(z%den for z in a):
        return {'status':'inconsistent'}
    x=tuple(z//den for z in a)
    if len(holes)==4:
        lo,hi=interval(x,v,bound,ordered)
        if lo>hi:
            return {'status':'inconsistent'}
        if lo<hi:
            return dict(status='ambiguous',possibilities=hi-lo+1,
                        first=rows(tuple(z+lo*b for z,b in zip(x,v))),
                        last=rows(tuple(z+hi*b for z,b in zip(x,v))),
                        step=rows(v))
        x=tuple(z+lo*b for z,b in zip(x,v))
    if (any(z<0 or z>bound for z in x) or
            (ordered and any(min(r)<0 for r in increments(x,bound))) or any(
            val is not None and dot(row,x)!=val for row,val in zip(M,y))):
        return {'status':'inconsistent'}
    return dict(status='unique',matrix=rows(x))


def recover(report,repair_one=False,ordered=False):
    if (type(report)!=dict or set(report)!={'schema','bound','readings'} or
            report['schema']!=SCHEMA):
        raise ValueError('wrong report schema')
    b,y=report['bound'],report['readings']
    if (type(b)!=int or b<1 or type(y)!=list or len(y)!=28 or
            any(z is not None and type(z)!=int for z in y)):
        raise ValueError('need positive bound and 28 integers or nulls')
    if repair_one and y.count(None)>1:
        raise ValueError('repair requires at most one known erasure')
    result=candidate(y,b,ordered)
    if not repair_one or result['status']=='unique':
        return result
    options=[]
    for i,z in enumerate(y):
        if z is not None:
            alt=candidate(y[:i]+[None]+y[i+1:],b,ordered)
            if alt['status']=='unique':
                options.append(dict(alt,repaired_index=i))
    return options[0] if len(options)==1 else {'status':'inconsistent'}


def decide(result,limit):
    """Declare a route cap only when every compatible table agrees."""
    if type(limit)!=int or limit<0:
        raise ValueError('nonnegative route cap required')
    if result['status']=='unique':
        return 'pass' if max(map(max,result['matrix']))<=limit else 'fail'
    if result['status']!='ambiguous':
        return 'unresolved'
    start=tuple(t for row in result['first'] for t in row)
    direction=tuple(t for row in result['step'] for t in row)
    lo,hi=interval(start,direction,limit)
    end=result['possibilities']-1
    if max(lo,0)>min(hi,end):
        return 'fail'
    if lo<=0 and hi>=end:
        return 'pass'
    return 'unresolved'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(required=True,dest='action')
    enc=sub.add_parser('encode')
    enc.add_argument('table',type=Path)
    enc.add_argument('--bound',type=int,required=True)
    dec=sub.add_parser('recover')
    dec.add_argument('report',type=Path)
    dec.add_argument('--max-per-route',type=int,help='maximum exclusions allowed on every route')
    dec.add_argument('--repair-one',action='store_true',
                     help='assume at most one error plus at most one erasure')
    dec.add_argument('--ordered',action='store_true',
                     help='require nondecreasing rows only if independently warranted')
    a=p.parse_args()
    try:
        if a.action=='encode':
            result=encode(json.loads(a.table.read_text()),a.bound)
        else:
            result=recover(json.loads(a.report.read_text()),a.repair_one,a.ordered)
            if a.max_per_route is not None:
                result['decision']=decide(result,a.max_per_route)
    except (OSError,ValueError) as exc:
        p.error(str(exc))
    print(json.dumps(result,indent=2))
    if result.get('status','unique')!='unique':
        raise SystemExit(2)


if __name__=='__main__':
    main()
