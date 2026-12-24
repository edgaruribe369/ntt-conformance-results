"""Exact binary-counter checks for simultaneous class quotas, Python 3.11+.

Compare verdicts at equal labels directly on small boxes, then check all
two-generator kernels on larger examples. Run with assertions enabled.
"""
from itertools import product
from collections import Counter


def kernels(N):
    """Hermite bases (m,0), (u,n) for every index-N subgroup.

    The first generator has order m. Modulo it the second has order n=N/m.
    Write n*g2=-u*g1 with 0<=u<m.
    """
    for m in range(1,N+1):
        if N%m==0:
            for u in range(m):
                yield m,u,N//m


def label(H,x,y):
    m,u,n=H
    k,j=divmod(y,n)
    return (x-u*k)%m,j


def direct(H,observations):
    """Require one verdict per observation, without the difference lemma."""
    seen={}
    for x,y,T,yes in observations:
        key=(T,label(H,x,y))
        if seen.setdefault(key,yes)!=yes:
            return False
    return True


def ceil2(v):
    return 1<<(v-1).bit_length()


def no_total(a,s):
    """The predicted minimum and an explicit cyclic update x+c*y."""
    D=3*a+2*s
    q=ceil2(D)
    if q>=5*a:
        return q,a
    if q==D+1:
        if a-s==1:
            return q,-a
        return 2*q,a
    return q,a+(q-3*a)//2


def first_pair_limit(a,s,H):
    """Check whether any signed differences between two rows cause errors."""
    m,u,n=H
    if m<a:
        return False
    for y in range(n,5,n):
        # For a hidden pair with second difference y, its first
        # difference is j = u*(y//n) mod m. Values in [1-a,a-1]
        # must all be <= -s and y must be >=3.
        j=(u*(y//n))%m
        if j<a or j-m>=(1-a if y<3 else 1-s):
            return False
    return True


def check_no_total():
    counts=Counter()
    for a in range(2,129):
        for s in range(1,a):
            D=3*a+2*s
            q=ceil2(D)
            N,c=no_total(a,s)
            assert N==q*(1+int(q==D+1 and a-s>=2))
            actual=[(x,y,None,x>=a-s and y>=2) for x in range(a) for y in range(5)]
            for size,step in ((D,a+s),(N,c)):
                assert direct((size,-step%size,1),actual)
            counts['boxes']+=1
            counts['extra_bit']+=int(N==2*q)
            counts['exception']+=int(q==D+1 and N==q)
            if a<=24 or q==D+1:
                valid=0
                for H in kernels(q):
                    ok=first_pair_limit(a,s,H)
                    if a<=24:
                        assert ok==direct(H,actual)
                        counts['direct_kernels']+=1
                    valid+=ok
                    counts['checked_kernels']+=1
                assert bool(valid)==(N==q),(a,s,valid,N,q)
    print('No total:',dict(counts))


def factorizations(q):
    for b in range(3,q):
        if b*b>q-1:
            return
        if (q-1)%b==0:
            yield (q-1)//b,b


def separate(a,b,j,t,H):
    """Construct a concrete equal-total passing and failing pair."""
    L=a+b-2
    r=(b-1,a-1,a-1)
    for sign in (1,-1):
        v=(sign*j,sign*t,sign*(-j-t))
        x=tuple(max(w,k) for w,k in zip(v,r))
        y=tuple(z-w for z,w in zip(x,v))
        if all(0<=z<=L for z in x+y):
            assert all(z>=k for z,k in zip(x,r))
            assert any(z<k for z,k in zip(y,r))
            assert sum(x)==sum(y)
            assert label(H,*x[:2])==label(H,*y[:2])
            return True
    return False


def reject(a,b,H):
    """Search an explicit contrary pair using the first b+1 rows."""
    m,u,n=H
    if m<a:
        return separate(a,b,m,0,H)
    for t in range(n,b+2,n):
        j=(u*(t//n))%m
        for k in (j,j-m):
            if abs(k)<a and separate(a,b,k,t,H):
                return True
    return False


def check_known_total():
    counts=Counter()
    for k in range(4,13):
        q=2**k
        for a,b in factorizations(q):
            assert a>=b+2 and a*b+1==q and ceil2(a)*ceil2(b)==2*q
            counts['factorizations']+=1
            if q<=64:
                L=a+b-2
                observations=[(x,y,x+y+z,x>=b-1 and min(y,z)>=a-1)
                              for x,y,z in product(range(L+1),repeat=3)]
                assert direct((a,0,b),observations)
                assert direct((ceil2(a),0,ceil2(b)),observations)
                counts['direct_boxes']+=1
            for H in kernels(q):
                assert reject(a,b,H),(q,a,b,H)
                counts['opposite_pairs']+=1
                if q<=64:
                    assert not direct(H,observations)
                    counts['direct_kernels']+=1
    print('Known total:',dict(counts))


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Enable assertions')
    check_no_total()
    check_known_total()
