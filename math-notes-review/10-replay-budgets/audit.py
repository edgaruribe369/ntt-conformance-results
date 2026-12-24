"""Independent checks on exact scheduling results, including failed saves."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations,product
from math import sqrt,comb,factorial
import unittest
from replay import (Model, candidates, evaluate, fixed, adaptive, reserve,
                    fixed_reserve, mean, mean_best, guarded)
from study import frozen


def compositions(n):
    for m in range(n):
        for cuts in combinations(range(1,n),m):
            yield tuple(b-a for a,b in zip((0,)+cuts,cuts+(n,)))


def exhaustive(M,S,B,H=-1,robust=False):
    """One-slot recursion. n is work at last restart. a is volatile progress.
    l is number of pending slots after starting the save. None is infeasible.
    """
    p = F(M.P,M.Q)
    @lru_cache(None)
    def v(n,a,l,t,b,h):
        if n==a: return F(1)
        if t<n-a: return None if h>=0 else F(0)
        def combine(good,bad):
            if good is None or bad is None:return None
            value=(1-p)*good+p*bad
            return min(good,value) if robust else value
        def lost(left):
            return v(n,0,0,t-1-M.r,left,max(-1,h-1))
        def write(ell,left):
            ok=(v(n-a,0,0,t-1,left,h) if ell==1 else
                v(n,a,ell-1,t-1,left,h))
            return combine(ok,lost(left))
        if l:
            return write(l,b)
        vals=[combine(v(n,a+1,0,t-1,b,h),lost(b))]
        if a and b:
            vals.append(write(M.c,b-1))
        return max((w for w in vals if w is not None),default=None)
    return v(M.n,0,0,M.n+S,B,H)


def exact_distribution(useful,overhead,horizon):
    """Forward active-slot law with fair failures and recovery of 0 or 2.
    Each time bucket holds state (stage, progress, writes, faults).
    """
    dist=[defaultdict(F) for _ in range(horizon+3)]
    dist[0][(0,0,0,0)]=F(1)
    mass=defaultdict(F)
    for t in range(horizon):
        for (i,a,b,h),p in dist[t].items():
            count=b+int(a==useful[i])
            for r in (0,2):
                dist[t+1+r][(i,0,count,h+1)]+=p/4
            if a+1<useful[i]+overhead[i]:
                dist[t+1][(i,a+1,count,h)]+=p/2
            elif i+1<len(useful):
                dist[t+1][(i+1,0,count,h)]+=p/2
            else:
                mass[(t+1,count,h)]+=p/2
    return mass


class Tests(unittest.TestCase):
    def test_validity(self):
        for args in [(1,1,1,0,1),(1,0,3,1,2),(0,), (2,2,-1)]:
            self.assertRaises(ValueError,Model,*args)

    def test_exchange_three_budgets(self):
        for c,d in product(range(3),repeat=2):
            for a,b in [(4,1),(3,1),(4,2),(3,2)]:
                if a+c<b+d+1:continue
                v=exact_distribution((a,b),(c,d),13)
                w=exact_distribution((a-1,b+1),(c,d),13)
                for t in range(4,14):
                    for j in range(1,5):
                        for f in range(4):
                            def cdf(r):
                                return sum(x for (l,i,h),x in r.items()
                                           if l<=t and i<=j and h<=f)
                            self.assertLessEqual(cdf(v),cdf(w))

    def test_all_compositions(self):
        for n in range(1,9):
            for c in (1,2):
                M=Model(n,c,1,1,3)
                opt=fixed(M,10,4)
                for x in compositions(n):
                    m=len(x)-1
                    if m>4:continue
                    V=evaluate(M,x,10,4-m)
                    for b in range(m,5):
                        for s,r in enumerate(V[b-m]):
                            self.assertGreaterEqual(opt[b][s][0],r)
                self.assertEqual(mean_best(M)[0],min(mean(M,x) for x in compositions(n)))

    def test_open_loop_by_weather(self):
        M=Model(4,2,1,1,2)
        for plan in compositions(4):
            m=len(plan)-1
            V=evaluate(M,plan,7,4-m)
            counts=[0]*5
            for weather in product((0,1),repeat=11):
                i=j=b=t=0
                while t<11:
                    if j==plan[i]: b+=1
                    if weather[t]:
                        t+=2;j=0;continue
                    t+=1
                    j+=1
                    if j==plan[i]+2*(i<m):
                        if i==m:
                            for h in range(b,5):counts[h]+=1
                            break
                        i+=1;j=0
            self.assertEqual(counts[m:], [s[7] for s in V])

    def test_slot_optimality(self):
        for n in range(1,7):
            for r in (0,1):
                M=Model(n,2,r,1,3)
                V,K=adaptive(M,10,3)
                for s,b in product((1,4,7,10),range(4)):
                    z=F(V[b][s][-1],M.Q**(n+s))
                    self.assertEqual(z,exhaustive(M,s,b))
                    self.assertEqual(z,frozen(M,K,n,s,b)[0])

    def test_conditional_hazard(self):
        for c in (1,2):
            M=Model(7,c,1,2,7)
            V,K=adaptive(M,12,4)
            for s,b in product((2,4,8,12),(1,2,4)):
                self.assertEqual(F(V[b][s][-1],7**(7+s)),exhaustive(M,s,b,robust=True))

    def test_guarded(self):
        for h in (1,2):
            M=Model(5,1,1,1,4)
            V,K=guarded(M,14,3,h)
            W=reserve(M,2,3)
            for s,b in product((3,6,8,10,12,14),range(4)):
                x=V[b][s][-1]
                self.assertEqual(x is None, W[h][b][-1]>s)
                self.assertEqual(None if x is None else F(x,4**(5+s)),exhaustive(M,s,b,h))

    def test_hard_fixed(self):
        M=Model(9,2,2)
        for h,b in product((1,2,3),range(6)):
            vals=[]
            for z in compositions(9):
                m=len(z)-1
                if m and m+h>b:continue
                vals.append(m*M.c+h*(M.r+max([x+M.c for x in z[:-1]]+[z[-1]])))
            self.assertEqual(min(vals),fixed_reserve(M,h,b))

    def test_single_failure(self):
        for c in (1,2,4):
            M=Model(32,c,1)
            W=reserve(M,1,8)
            for b in range(9):
                for n in range(1,33):
                    got=M.r+n
                    for m in range(1,min(n,b+1)):
                        x=(n+c*(m*(m+1)//2+m)+m)//(m+1)
                        got=min(got,M.r+max(x,m*c+1))
                    self.assertEqual(got,W[1][b][n])

    def test_capped_coefficient(self):
        def Z(h,b):
            return sum(F(comb(b,j),factorial(h-j))
                       for j in range(min(h,b)+1))
        def rho(h,b):
            return Z(h-1,b)/Z(h,b)
        for c in (1,2,5):
            M=Model(45,c,1)
            W=reserve(M,6,10)
            for h,b in product(range(1,7),range(1,11)):
                A,D=rho(h,b-1),rho(h-1,b-1)
                self.assertEqual(A*(1+D)/(1+A),rho(h,b))
                self.assertLessEqual(rho(h,b)-rho(h-1,b),1)
                for n in range(1,46):
                    gap=W[h][b][n]-rho(h,b)*n
                    self.assertGreaterEqual(gap,0)
                    self.assertLessEqual(gap,(h+b)*(h+c+M.r+1))

    def test_square_root_enclosure(self):
        for c in (1,2,4):
            M=Model(30,c,2)
            W=reserve(M,4,M.n+4)
            beta=0
            for h in range(1,5):
                beta=(beta+sqrt(beta**2+8))/2
                for i,z in enumerate(W[h][-1][1:],1):
                    x=beta*sqrt(i*c)
                    self.assertLessEqual(x-h*c/2,z+1e-12)
                    self.assertLessEqual(z,x+h*(1+c+M.r)+1e-12)


if __name__=='__main__':
    unittest.main()
