"""Independent enumerations and exact certificates for the restore study."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb
from random import Random
import unittest
from drill import (draw_plan, game, hierarchy, miss, pair_rows, partitions,
                   pooled, prefix, profiles, solve, uniform_loss)
from study import A, B


def brute(n,t,x,g):
    hits=total=0
    for r in set(permutations(t)):
        for draws in product(*(combinations(range(n),v) for v in r)):
            h=sum(sum(i<bad for i in group) for group,bad in zip(draws,x))
            hits += h<=g
            total += 1
    return Q(hits,total)


class TestDrill(unittest.TestCase):
    def test_partitions(self):
        for k in range(10):
            expected = {r for r in product(range(4),repeat=3) if sum(r)==k and
                        tuple(sorted(r,reverse=True))==r}
            self.assertEqual(set(partitions(k,3,3)),expected)

    def test_small_masks(self):
        for t in ((2,0,0),(2,1,0),(2,2,1),(1,1,1)):
            for x in product(range(3),repeat=3):
                for g in (0,1,2):
                    self.assertEqual(brute(2,t,x,g),miss(2,t,x,g))

    def test_saturated_rows_cover_all(self):
        for b in range(16):
            ts = profiles(3,4,2,3,b)
            for t in product(range(4),repeat=3):
                if sum(t)+2*sum(d>0 for d in t)<=b:
                    self.assertTrue(any(all(a<=b for a,b in zip(sorted(t,reverse=True),v))
                                        for v in ts))

    def test_profile_budget(self):
        for t in profiles(10,8,3,5,65):
            self.assertLessEqual(sum(t)+3*sum(d>0 for d in t),65)
            self.assertLessEqual(max(t),5)

    def test_pooled(self):
        for k in range(7):
            for d in range(7):
                counts=[len(set(s)&set(range(k))) for s in combinations(range(6),d)]
                for g in (0,1):
                    self.assertEqual(pooled(6,d,k,g),Q(sum(x<=g for x in counts),len(counts)))

    def test_conditional_completion(self):
        # Two marked positions in the first archive. Add two random failures.
        for t in ((1,1,1),(2,1,0),(3,2,2)):
            for g in (0,1,2):
                q=Q(0)
                for a,b in combinations(range(2,9),2):
                    x=tuple((2 if i==0 else 0)+(a//3==i)+(b//3==i) for i in range(3))
                    q+=miss(3,t,x,g)
                self.assertEqual(q/comb(7,2),prefix(3,t,(2,0,0),4,g))

    def test_pair_relaxation(self):
        for k in range(2,10):
            for t in ((1,1,1),(2,1,0),(3,2,2)):
                self.assertEqual(pair_rows(3,t,k),
                                 (prefix(3,t,(2,0,0),k),prefix(3,t,(1,1,0),k)))

    def test_simple_game(self):
        v,p,q=game([[1,0],[0,2]])
        self.assertEqual(v,Q(2,3))
        self.assertEqual(p,{0:Q(2,3),1:Q(1,3)})
        self.assertEqual(p,q)

    def test_tiny(self):
        v,p,_,(f,_)=solve(2,3,1,2,4,2)
        self.assertEqual(v,Q(2,5))
        self.assertEqual(p,{(2,0):Q(2,5),(1,1):Q(3,5)})
        self.assertEqual(f,Q(4,9))

    def test_projection(self):
        for g in (0,1):
            vals = [hierarchy(4,4,2,3,13,5,j,g) for j in range(6)]
            self.assertEqual(vals[-1][0],vals[-1][1])
            self.assertEqual(vals[0][0],vals[1][0])
            self.assertTrue(all(a[0]<=b[0] for a,b in zip(vals,vals[1:])))
            self.assertTrue(all(lo<=vals[-1][0]<=hi for lo,hi,_,_ in vals))

    def test_optimum(self):
        v,p,q,(f,_)=solve(10,8,3,5,65,5)
        self.assertEqual(v,Q(108951,2319508))
        self.assertEqual(p[A],Q(1458431,2319508))
        self.assertEqual(f,Q(6717,131072))
        self.assertEqual(q[(5,)+(0,)*9],Q(100645,579877))

    def test_direct_dual(self):
        for t in profiles(10,8,3,5,65):
            same = Q(sum(comb(8-d,5) for d in t),10*comb(8,5))
            separate = Q(sum(product_int(8-d for d in z) for z in combinations(t,5)),
                         comb(10,5)*8**5)
            self.assertGreaterEqual(100645*same+479232*separate,Q(108951,4))

    def test_hard_decision(self):
        for b,k,passes in [(64,5,False),(65,4,False),(65,5,True),(66,5,True)]:
            self.assertEqual(solve(10,8,3,5,b,k)[0]<=Q(1,20),passes)

    def test_rounding_interval(self):
        for p in (Q(31,52),Q(315647,402580),Q(5,8)):
            worst = max(p*miss(8,A,x)+(1-p)*miss(8,B,x) for x in partitions(5,10,8))
            self.assertEqual(worst,Q(53,1120) if p==Q(5,8) else Q(1,20))

    def test_missing(self):
        t=profiles(10,8,3,5,65)
        M=[[uniform_loss(8,r,x) for x in partitions(5,10,8)] for r in t]
        self.assertEqual(game(M)[0],Q(371454149,7093883853))
        self.assertEqual(solve(10,8,3,5,65,5,1)[0],Q(2333,10885))
        self.assertGreater(solve(10,8,3,5,80,5,1)[0],Q(1,20))

    def test_draw(self):
        rng = Random(251)
        seen=set()
        for _ in range(100):
            plan=draw_plan(rng)
            self.assertTrue(all(len(group)==len(set(group)) and
                                all(0<=i<8 for i in group) for group in plan))
            seen.add(tuple(sorted(map(len,plan),reverse=True)))
        self.assertEqual(seen,{A,B})

    def test_degenerate(self):
        self.assertEqual(solve(2,3,1,3,1,1)[0],1)
        self.assertEqual(solve(2,3,1,3,8,1)[0],0)
        for args in ((2,2,1,3,1,1),(2,2,1,2,1,5),(2,2,1,2,1,0)):
            with self.assertRaises(ValueError):
                solve(*args)


def product_int(items):
    result=1
    for n in items:
        result *= n
    return result


if __name__=="__main__":
    unittest.main()
