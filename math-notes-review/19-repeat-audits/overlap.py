"""Two-date flat-inventory sampling. Exact probabilities, no external solver."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb as C
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'14-restore-audits'))
from drill import game


def overlaps(N,b):
    return range(max(0,2*b-N),b+1)


def neutral(N,b,j):
    return Q(C(b,j)*C(N-b,b-j),C(N,b))


@lru_cache(None)
def column(N,K,n,h):
    """All row costs for a fixed failure intersection h."""
    assert 1<=n<=N-K and 1<=K and h in overlaps(N,K)
    p=Q(C(N-K,n),C(N,n))
    m=[Q(C(N-2*K+h,t))*Q(C(n,t),C(N-K,t))**2 for t in range(n+1)]
    inv=[sum((-1)**(t-j)*C(t,j)*m[t] for t in range(j,n+1)) for j in range(n+1)]
    assert sum(inv)==1 and min(inv)>=0
    return tuple(p*p*inv[j]/neutral(N,n,j) for j in overlaps(N,n))


def solve(N,K,n,h0):
    """Value, overlap lottery, lower-bound distribution on failure intersections."""
    if min(n,K)<1 or n+K>N or h0 not in overlaps(N,K):
        raise ValueError('require 1 <= n,K, n+K <= N and a feasible h0')
    H=range(h0,K+1)
    J=overlaps(N,n)
    A=tuple(zip(*(column(N,K,n,h) for h in H)))
    value,x,y=game(A)
    policy={J[i]:w for i,w in x.items()}
    lower={H[i]:w for i,w in y.items()}
    assert all(sum(policy.get(j,0)*z for j,z in zip(J,row))<=value for row in zip(*A))
    assert all(sum(lower.get(h,0)*z for h,z in zip(H,row))>=value for row in A)
    assert sum(policy.values())==sum(lower.values())==1 and min(*policy.values(),*lower.values())>0
    return value,policy,lower


@lru_cache(None)
def threshold(N,K,n):
    """Minimum quotient and grid values of an attaining nonnegative polynomial."""
    if min(n,K)<1 or n+K>N:
        raise ValueError('require 1 <= n,K and n+K <= N')
    from math import prod
    D=overlaps(N,K)
    v=[neutral(N,K,h) for h in D]
    options=[]
    for roots in combinations(D,min(n,K)-1):
        values=tuple(prod(h-r for r in roots) for h in D)
        if max(values)<=0:
            values=tuple(-z for z in values)
        if min(values)<0:
            continue
        weights=[w*z for w,z in zip(v,values)]
        options.append((sum(h*w for h,w in zip(D,weights))/sum(weights),values))
    return min(options)


def improve(N,K,n,h0):
    """Construct a strict improvement on fresh sampling when one exists."""
    H,J=overlaps(N,K),overlaps(N,n)
    rho,f=threshold(N,K,n)
    if h0 not in H or h0<=rho:
        raise ValueError('need feasible persistence strictly above the threshold')
    y0=N-2*K+H[0]
    direction=[(h-h0)*z for h,z in zip(H,f)]
    mean=sum(neutral(N,K,h)*z for h,z in zip(H,direction))
    assert mean<0
    # Interpolate in C(N-2K+h,t) via forward differences, shifting by y0.
    delta=[z-mean for z in direction]
    coeff=[]
    for t in range(min(n,K)+1):
        coeff.append(delta[0])
        delta=[b-a for a,b in zip(delta,delta[1:])]
    # C(Y-y0,t) = sum_l C(Y,l) C(-y0,t-l).
    def negative(t):
        return Q(1) if t==0 else Q((-1)**t*C(y0+t-1,t))
    A=[sum(coeff[t]*negative(t-l) for t in range(l,len(coeff))) for l in range(len(coeff))]
    scores={j:sum(a*C(j,t)*Q(C(N-K,t),C(n,t))**2 for t,a in enumerate(A)) for j in J}
    eps=1/max(scores.values())
    policy={j:neutral(N,n,j)*(1-eps*scores[j]) for j in J}
    p2=Q(C(N-K,n),C(N,n))**2
    assert min(policy.values())>=0 and sum(policy.values())==1
    for h,m in zip(H,direction):
        cost=sum(policy[j]*c for j,c in zip(J,column(N,K,n,h)))
        assert cost==p2*(1-eps*(m-mean))
        if h>=h0:
            assert cost<p2
    return {j:w for j,w in policy.items() if w}


def check_small():
    from collections import Counter
    pairs=rows=0
    for N in range(2,10):
        for K in range(1,N):
            for n in range(1,N-K+1):
                samples=[set(x) for x in combinations(range(N),n)]
                for h in overlaps(N,K):
                    F,G=set(range(K)),set(range(K-h,2*K-h))
                    hits=Counter()
                    total=Counter()
                    for A in samples:
                        for B in samples:
                            j=len(A&B)
                            total[j]+=1
                            if not A&F and not B&G:
                                hits[j]+=1
                    assert tuple(Q(hits[j],total[j]) for j in overlaps(N,n))==column(N,K,n,h)
                    pairs+=sum(total.values())
                    rows+=len(total)
    print("Direct sample pairs, matrix cells:",pairs,rows)


def check_threshold():
    count=gains=0
    for N in range(2,15):
        for K in range(1,N):
            for n in range(1,N-K+1):
                base=Q(C(N-K,n),C(N,n))**2
                rho,_=threshold(N,K,n)
                if n==1:
                    assert rho==Q(K*K,N)
                if n==2 and K>=2:
                    assert rho==Q(K*(K-1),N-1)
                for h0 in overlaps(N,K):
                    opt,policy,dual=solve(N,K,n,h0)
                    assert (opt==base)==(h0<=rho)
                    if h0>rho:
                        assert improve(N,K,n,h0)
                        gains+=1
                    count+=1
    print("Exact games, constructive improvements:",count,gains)


def examples():
    for N,K,n in ((12,5,2),(20,8,3),(80,5,35)):
        print("Parameters",N,K,n,"threshold",threshold(N,K,n)[0])
        for h0 in overlaps(N,K):
            assert column(N,K,n,h0)[0]==max(column(N,K,n,h)[0] for h in range(h0,K+1))
            val,x,y=solve(N,K,n,h0)
            print("Persistence",h0,"value",val,"percent",round(float(val)*100,7),
                  "disjoint percent",round(float(column(N,K,n,h0)[0])*100,7),
                  "policy",x,"dual",y)
    assert solve(12,5,2,2)==(Q(567,5632),{0:Q(225,256),2:Q(31,256)},
                             {2:Q(245,256),5:Q(11,256)})
    assert solve(80,5,35,1)[0]==Q(48811937,41742053496)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check_small()
    check_threshold()
    examples()
