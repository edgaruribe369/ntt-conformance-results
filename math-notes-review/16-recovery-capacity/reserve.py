"""Integer contracts for heterogeneous replacement windows. No operational input.

Dates are one-based. A job triple is (release, due, count). The capacity
lost on an outage date is all its ordinary service, never the protected rate.
Methods return None if no finite pool works. Do not confuse 0 and None.
"""
from itertools import combinations
from bisect import insort
from dataclasses import dataclass


def prefix(x):
    z=[0]
    for v in x:
        z.append(z[-1]+v)
    return z


@dataclass(frozen=True)
class Result:
    price: int
    outages: tuple
    cumulative: tuple
    # Each tuple is (start, decision, end, counterfactual later loss dates, value).
    chain: tuple

    @property
    def uses(self):
        return tuple(y-x for x,y in zip((0,)+self.cumulative,self.cumulative))


class Reserve:
    """Known release windows, positive-capable emergency service, global loss limit."""
    def __init__(self,ordinary,jobs,loss_limit):
        ordinary=tuple(ordinary)
        self.n=n=len(ordinary)
        if not n or any(type(z)!=int or z<0 for z in (*ordinary,loss_limit)):
            raise ValueError('empty horizon or invalid capacities')
        self.f=f=min(loss_limit,n)
        self.c=(0,)+ordinary
        self.C=prefix(ordinary)
        self.jobs=tuple(jobs)
        due=[[] for _ in range(n+1)]
        for a,b,count in self.jobs:
            if (any(type(z)!=int for z in (a,b,count)) or not 1<=a<=b<=n or count<0):
                raise ValueError('expected (release,deadline,count) on 1..T')
            due[b].append((a,count))
        # D[a][b] counts jobs whose full eligibility lies within [a,b].
        self.D=[[0]*(n+1) for _ in range(n+1)]
        self.top={}
        rel=[0]*(n+1)
        for b in range(1,n+1):
            for r,q in due[b]:
                rel[r]+=q
            weight=0
            high=[]
            for a in range(b,0,-1):
                weight+=rel[a]
                self.D[a][b]=weight
                insort(high,self.c[a],key=lambda x:-x)
                del high[f:]
                self.top[a,b]=prefix(high)

    def largest(self,a,b,k):
        return self.top[a,b][min(k,b-a+1)] if b>=a else 0

    def rates(self,p):
        v=(p,)*self.n if type(p)==int else tuple(p)
        if len(v)!=self.n or any(type(x)!=int or x<0 for x in v):
            raise ValueError('need one nonnegative integer limit per date')
        return v

    def scenarios(self):
        for j in range(self.f+1):
            yield from combinations(range(1,self.n+1),j)

    def limit(self):
        """Minimum constant delivery cap and an interval forcing it."""
        candidates=[(0,1,1)]
        for a in range(1,self.n+1):
            for b in range(a,self.n+1):
                delta=self.D[a][b]-self.C[b]+self.C[a-1]+self.largest(a,b,self.f)
                candidates.append(((delta+b-a)//(b-a+1),a,b))
        return max(candidates)

    def feasible(self,p):
        P=prefix(self.rates(p))
        return all(self.D[a][b]+self.largest(a,b,self.f)
                   <=self.C[b]-self.C[a-1]+P[b]-P[a-1]
                   for a in range(1,self.n+1) for b in range(a,self.n+1))

    def policy(self,p,w,outages):
        """Least cumulative reserve on one history with w dates of reliable preview.

        The complete history is passed for replay. At t only announced dates through
        min(T,t+w) are used. A node with no positive increment inherits its parent.
        """
        if type(w)!=int or w<0:
            raise ValueError('invalid preview')
        gone=tuple(sorted(outages))
        n,f=self.n,self.f
        if (len(gone)>f or len(set(gone))!=len(gone)
            or any(type(t)!=int or not 1<=t<=n for t in gone)):
            raise ValueError('invalid outages')
        limits=self.rates(p)
        if not self.feasible(limits):
            return None
        P=prefix(limits)
        S=prefix(self.c[t] if t not in gone else 0 for t in range(1,n+1))
        V=[0]
        back=[None]
        for t in range(1,n+1):
            u=min(t+w,n)
            unused=f-sum(d<=u for d in gone)
            best=V[-1]
            cut=None
            for a in range(1,t+1):
                for b in range(t,n+1):
                    v=min(b,u)
                    available=S[v]-S[a-1]+self.C[b]-self.C[v]-self.largest(u+1,b,unused)
                    need=self.D[a][b]-available-(P[b]-P[t])
                    if V[a-1]+need>best:
                        best=V[a-1]+need
                        cut=(a,t,b,unused,need)
            if not 0<=best-V[-1]<=limits[t-1]:
                raise ArithmeticError('invalid local delivery')
            V.append(best)
            back.append(cut)
        t=n
        chain=[]
        while t>0:
            if back[t] is None:
                t-=1
            else:
                a,t,b,unused,need=back[t]
                shadow=sorted(range(t+w+1,b+1),key=lambda d:(-self.c[d],d))[:unused]
                chain.append((a,t,b,tuple(shadow),need))
                t=a-1
        return Result(V[-1],gone,tuple(V[1:]),tuple(reversed(chain)))

    def worst(self,p,w=0):
        """Enumerate the outer history maximum. Use fast() for w=0 and long calendars."""
        p=self.rates(p)
        if not self.feasible(p):
            return None
        return max((self.policy(p,w,z) for z in self.scenarios()),key=lambda x:x.price)

    def fast(self,p):
        """No preview. Polynomial value computation with a witnessing history."""
        rates=self.rates(p)
        if not self.feasible(rates):
            return None
        P=prefix(rates)
        f,n=self.f,self.n
        A=[[0]*(min(t,f)+1) for t in range(n+1)]
        parent=[[None]*len(row) for row in A]
        for t in range(1,n+1):
            for l in range(min(t,f)+1):
                k0=int(l==t)
                best=A[t-1][l-k0]
                cut=(t,k0)
                if l and A[t-1][l-1]>best:
                    best=A[t-1][l-1]
                    cut=(t,1)
                for a in range(1,t+1):
                    base=max(self.D[a][b]-(self.C[b]-self.C[a-1])
                             -(P[b]-P[t])+self.largest(t+1,b,f-l) for b in range(t,n+1))
                    for k in range(max(0,l-a+1),min(t-a+1,l)+1):
                        x=A[a-1][l-k]+base+self.largest(a,t,k)
                        if x>best:
                            best=x
                            cut=(a,k)
                A[t][l]=best
                parent[t][l]=cut
        l=max(range(f+1),key=A[n].__getitem__)
        t=n
        gone=[]
        while t:
            a,k=parent[t][l]
            gone.extend(sorted(range(a,t+1),key=lambda d:(-self.c[d],d))[:k])
            l-=k
            t=a-1
        result=self.policy(rates,0,gone)
        if result.price!=max(A[n]):
            raise ArithmeticError('witness mismatch')
        return result

    def exact_rate(self,budget):
        """Smallest uniform rate permitting this total pool without preview."""
        if type(budget)!=int or budget<0:
            raise ValueError('expected a nonnegative integer budget')
        lo,hi=self.limit()[0],sum(j[2] for j in self.jobs)
        if self.fast(hi).price>budget:
            return None
        while lo<hi:
            mid=(lo+hi)//2
            if self.fast(mid).price<=budget:
                hi=mid
            else:
                lo=mid+1
        return lo


EXAMPLE=[(1,2,384),(3,4,416),(5,6,480),(7,8,352),(2,5,64),(4,8,96)]

if __name__=='__main__':
    model=Reserve([256]*8,EXAMPLE,1)
    print('minimum rate, start, end',model.limit())
    for rate in (111,112,128,160,192,224):
        print(rate,model.fast(rate))
    print('minimum rate with a 224-unit pool',model.exact_rate(224))


def paired_blocks(m,d,f,scale=1):
    """Sharp family, all windows contain exactly two consecutive dates."""
    if not (m>=1 and d>=2 and scale>=1):
        raise ValueError('invalid blocks')
    base=[1]+list(range(1,d-1))+[d]
    q=base[1:]
    q[0]+=base[0]
    jobs=[(b*d+i,b*d+i+1,scale*x) for b in range(m) for i,x in enumerate(q,1)]
    return Reserve([x*scale for x in base]*m,jobs,f)
