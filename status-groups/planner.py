# SPDX-License-Identifier: MIT
"""Certified fixed-count stress model for equal-sized OCSP records."""
from collections import Counter
from itertools import accumulate
from measure import size, PROFILE
from bands import solve


def shapes(n,L,B,low=1):
    """Nondecreasing cardinalities. Intended for modest shape counts."""
    if not L:
        if n==0:
            yield ()
        return
    for k in range(max(low,n-(L-1)*B),min(B,n//L)+1):
        for rest in shapes(n-k,L-1,B,k):
            yield (k,)+rest


def balance(w,k):
    # Row allocation of Vila and Pereira. Values descending, k entries per bin.
    b=len(w)//k
    out=[[] for _ in range(b)]
    for i in range(0,len(w),b):
        out.sort(key=sum)
        for block,value in zip(out,w[i:i+b],strict=True):
            block.append(value)
    return out


def score(groups,r,sizes,d):
    loads=[sum(g) for g in groups for _ in g]
    return (sum(sum(g)*sizes[len(g)-1] for g in groups)
            + d*sum(sorted(loads,reverse=True)[:r]))


def bound(w,k,r):
    """Lower bounds on partial sums of the descending repeated loads."""
    b=len(w)//k
    prefix=list(accumulate(w,initial=0))
    z=[max((j*prefix[-1]+b-1)//b,
           prefix[j]+prefix[-1]-prefix[len(w)-j*(k-1)])
       for j in range(b+1)]
    return [(k-t%k)*z[t//k]+(t%k)*z[(t+k-1)//k]
            for t in range(min(r,len(w))+1)]


def plan(weights,L,B,r,alg='ML-DSA-44',reason=False):
    w=sorted(weights,reverse=True)
    n=len(w)
    d=22 if reason else 17
    if (not 1<=L<=n<=B*L or not 0<=r<=n or min(w)<0
        or any(type(x)!=int for x in w) or d*r>=144):
        raise ValueError('Infeasible or outside strict ordering regime')
    sizes=[size(alg,k) for k in range(1,B+1)]
    if any(size(alg,k,j,reason)!=sizes[k-1]+d*j for k in range(1,B+1)
           for j in range(min(r,k)+1)):
        raise ValueError('DER jump inside stress range')
    best=lb=decision=None
    count=0
    for shape in shapes(n,L,B):
        count+=1
        start=base=0
        dp=[0]
        groups=[]
        for k,t in Counter(shape).items():
            v=w[start:start+k*t]
            start+=k*t
            rows=balance(v,k)
            # A second construction isolates the heaviest count. Take
            # the smaller peak when no other load in this run can matter.
            if t>1 and k>=r and k>1:
                alt=[[v[0]]+v[1-k:]]+balance(v[1:1-k],k)
                if max(map(sum,alt))<max(map(sum,rows)):
                    rows=alt
            groups.extend(rows)
            base+=sum(v)*sizes[k-1]
            row=bound(v,k,r)
            dp=[max(dp[i-j]+row[j] for j in range(max(0,i-len(dp)+1),
                                                  min(i+1,len(row))))
                for i in range(min(start,r)+1)]
        lower=base+d*dp[-1]
        upper=score(groups,r,sizes,d)
        assert lower<=upper
        if best is None or best>upper:
            best,decision=upper,groups
        lb=lower if lb is None else min(lower,lb)
    assert sorted((x for g in decision for x in g),reverse=True)==w
    return lb,best,decision,count


def report():
    for alg in PROFILE:
        for limit in (4096,8192,65527):
            caps=[max([0]+[k for k in range(1,513) if size(alg,k,min(k,r))<=limit])
                  for r in (0,1,8,512)]
            print(alg,limit,'capacity for 0,1,8,all revoked',*caps)
    for n,L,B in [(64,8,12),(100,10,12),(512,32,16)]:
        sizes=[size('ML-DSA-44',k) for k in range(1,B+1)]
        cases={'flat':[1]*n, 'rank':[10000//j for j in range(1,n+1)],
               'tier':[100]*(n//4)+[10]*(n//4)+[1]*(n//2)}
        for name,w in cases.items():
            base,shape=solve(w,L,sizes)
            pos=0
            sorted_groups=[]
            for k in sorted(shape):
                sorted_groups.append(w[pos:pos+k])
                pos+=k
            assert score(sorted_groups,0,sizes,17)==base
            print(n,L,B,name,'W',sum(w),'nominal',base,'shape',dict(Counter(shape)))
            for r in (1,8):
                lo,hi,g,c=plan(w,L,B,r)
                orig=score(sorted_groups,r,sizes,17)
                print('r',r,'shapes',c,'sorted',orig,'lower',lo,'upper',hi,
                      'saving',orig-hi,'gap',hi-lo,'plan',dict(Counter(map(len,g))))
    for n,L,B in [(512,32,64),(4096,64,128)]:
        w=[10000//j for j in range(1,n+1)]
        for alg in PROFILE:
            sz=[size(alg,k) for k in range(1,B+1)]
            base,shape=solve(w,L,sz)
            eq=sum(w)*sz[n//L-1]
            reverse=sum(x*y for x,y in zip(reversed(w),
                        sorted(sz[k-1] for k in shape for _ in range(k)),strict=True))
            print('reverse',reverse,'break-even fraction',(eq-base)/(reverse-base))
            print(n,L,B,alg,'nominal',base,'equal',eq,'saving',eq-base,
                  'mean saved',round((eq-base)/sum(w),3),'shape',min(shape),max(shape))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    report()
