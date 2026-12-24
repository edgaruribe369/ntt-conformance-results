"""Small exact supplemental quota reports with a trusted total.

Run python3 -B audit_total.py with the standard library. No main encoder
is imported. Subtracting the trusted total times the last generator turns
each report into an additive map on the first d-1 counts. Each kernel is
a finite-index subgroup of Z^(d-1) and its index is the map's image order.
Column Hermite forms enumerate all such kernels of each order. For each
one we test the actual verdict at every count vector, grouped by total
and label, independently of any difference criterion.
"""
from collections import Counter
from itertools import product
from math import prod


def vectors(L):
    return product(*(range(u+1) for u in L))


def verdict(x,r):
    return all(v>=q for v,q in zip(x,r))


def diagonals(n,d):
    if d==0:
        if n==1:
            yield ()
        return
    if d==1:
        yield (n,)
        return
    for factor in range(1,n+1):
        if n%factor==0:
            for tail in diagonals(n//factor,d-1):
                yield (factor,)+tail


def forms(index,d):
    """Columns of upper triangular Hermite matrices of specified index."""
    for diag in diagonals(index,d):
        positions=[(i,j) for i in range(d) for j in range(i+1,d)]
        for off in product(*(range(diag[i]) for i,j in positions)):
            col=[[0]*d for _ in range(d)]
            for i in range(d):
                col[i][i]=diag[i]
            for (i,j),v in zip(positions,off):
                col[j][i]=v
            yield tuple(tuple(c) for c in col)


def reduce_label(z,columns):
    a=list(z)
    for i in range(len(columns)-1,-1,-1):
        col=columns[i]
        q,a[i]=divmod(a[i],col[i])
        for j in range(i):
            a[j]-=q*col[j]
    return tuple(a)


def exact_minimum(L,r,bound):
    box=[(x[:-1],sum(x),verdict(x,r)) for x in vectors(L)]
    checked=0
    for order in range(1,bound+1):
        found=False
        for columns in forms(order,len(L)-1):
            checked+=1
            tags={}
            for y,t,ok in box:
                k=(t,reduce_label(y,columns))
                if tags.setdefault(k,ok)!=ok:
                    break
            else:
                found=True
        if found:
            return order,checked
    raise AssertionError(("upper bound failed",L,r,bound))


def lift(x,L,r,p,T):
    """Lift nonpivot residues into their passing intervals, then use T."""
    y=[a+(v-a)%(u-a+1) for a,v,u in zip(r,x,L)]
    y[p]=T-sum(y)+y[p]
    return tuple(y)


def slice_bound(L,s,p):
    sizes=Counter(sum(x) for x in vectors([v-1 for i,v in enumerate(s) if i!=p]))
    return max(sum(sizes[t-j] for j in range(L[p]+1)) for t in range(sum(L)+1))


def audit_boxes():
    specs=[(u,r) for u in range(1,4) for r in range(1,u+1)]
    tested=wide=points=forms_checked=smaller=0
    for d in range(1,4):
        for spec in product(specs,repeat=d):
            L,r=zip(*spec)
            s=tuple(u-q+1 for u,q in spec)
            p=max(range(d),key=lambda i:(-s[i],L[i]))
            cap=prod(s)//s[p]
            general_lower=max(slice_bound(L,s,i) for i in range(d))
            optimal,n=exact_minimum(L,r,cap)
            forms_checked+=n
            assert general_lower<=optimal<=cap
            if L[p]>=sum(s)-s[p]-d+1:
                assert optimal==cap
                wide+=1
            if d==2:
                assert optimal==min(cap,L[p]+1)
            smaller+=optimal<cap
            tested+=1
            for x in vectors(L):
                out=lift(x,L,r,p,sum(x))
                ok=r[p]<=out[p]<=L[p]
                assert ok==verdict(x,r)
                if ok:
                    assert x==out
                points+=1
    print("Small boxes",tested,"wide",wide,"inputs",points,
          "Hermite forms",forms_checked,"below product",smaller)


def audit_narrow():
    tested=points=forms_checked=0
    for a in range(1,13):
        for extra1,extra2 in ((0,0),(1,2),(3,1)):
            L=(a+extra1,a+extra2,1)
            r=(extra1+1,extra2+1,1)
            k=2*a-1
            assert slice_bound(L,(a,a,1),2)==k
            labels={}
            for x in vectors(L):
                key=(sum(x),(x[0]-x[1])%k)
                if verdict(x,r):
                    assert labels.setdefault(key,x)==x
                else:
                    assert labels.setdefault(key,None) is None
                points+=1
            if a<=5:
                opt,n=exact_minimum(L,r,k)
                assert opt==k
                forms_checked+=n
            tested+=1
    print("Narrow families",tested,"inputs",points,"small Hermite forms",forms_checked)


def hex_label(x,h,k,N):
    # Adjugate times the first two counts. This pair denotes one of N
    # reachable group elements. It is not a packed representation.
    return ((k*x[0]-h*x[1])%N,(h*x[0]+(h+k)*x[1])%N)


def audit_homogeneous():
    counts=forms_checked=0
    for s in range(1,25):
        L=(s,)*3
        h,k=(s+1)//2,(s+2)//2
        N=h*h+h*k+k*k
        assert N==(3*(s+1)**2+3)//4
        labels={}
        sizes=Counter()
        for x in vectors(L):
            tag=(sum(x),hex_label(x,h,k,N))
            assert labels.setdefault(tag,x)==x
            sizes[sum(x)]+=1
            counts+=1
        assert max(sizes.values())==N
        assert len({tag for t,tag in labels})==N
        if s<=8:
            opt,n=exact_minimum(L,(1,1,1),min(N,s*s))
            assert opt==min(N,s*s)
            forms_checked+=n
    print("Homogeneous triples through 24, inputs",counts,
          "Hermite forms through 8",forms_checked)


def eight_classes():
    L,r=(100,)*8,(95,)*8
    total=sum(0<=35-sum(v)<=100 for v in product(range(6),repeat=7))
    assert total==6**7==279936 and (total-1).bit_length()==19
    # Stale totals may lead to false passes. Both vectors share residues.
    x=(95,)*8
    y=(89,)+(95,)*7
    assert verdict(x,r) and not verdict(y,r)
    assert lift(x,L,r,7,sum(x))==lift(y,L,r,7,sum(x))==x
    assert lift(y,L,r,7,sum(y))[7]<95
    print("Eight classes need",total,"supplemental labels, 19 bits")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    audit_boxes()
    audit_narrow()
    audit_homogeneous()
    eight_classes()

