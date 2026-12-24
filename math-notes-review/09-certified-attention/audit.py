"""Independent finite checks of score witnesses, rounding and joint margins."""
import unittest
import itertools as I
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from certify import Weights, bounds, winner
from scalar import maximize, evaluate, top, interval, events_bound


def feasible(block):
    v,a,b,t = block
    return (ds for ds in I.product(range(a,b+1), repeat=len(v)) if t is None or sum(ds)==t)


def enumerate_scores(blocks, base=2):
    for ds in I.product(*(feasible(p) for p in blocks)):
        a,b = evaluate(blocks, ds, base)
        yield a/b


class Scalar(unittest.TestCase):
    def test_threshold_witnesses(self):
        # 81 ordered value assignments x 9 totals x 5 thresholds.
        for v in I.product([-1,0,2],repeat=4):
            for s in range(9):
                p = (v,1,3,4+s)
                for t in (-1,0,F(1,3),1,3):
                    def objective(d):
                        return sum((x-t)*3**(3-y) for x,y in zip(v,d))
                    z = maximize(p,t,3)
                    self.assertEqual(objective(z),max(map(objective,feasible(p))))

    def test_multiblock_ratio(self):
        for a,b in I.product(range(7),range(5)):
            p = [((1,-4,3),0,2,a),((F(3,7),-2),1,3,2+b),((0,1),1,1,2)]
            for base in (2,3,5):
                lo,hi,k=interval(p,base)
                qs=list(enumerate_scores(p,base))
                self.assertEqual((lo,hi),(min(qs),max(qs)))
                self.assertLessEqual(k,events_bound(p))

    def test_no_sums(self):
        p=[((-1,5,3),0,3,None),((0,2),0,1,None)]
        vals=list(enumerate_scores(p))
        self.assertEqual(interval(p)[:2],(min(vals),max(vals)))

    def test_equal_and_fixed(self):
        self.assertEqual(interval([((17,17,17),3,11,23)]),(17,17,1))
        self.assertEqual(top([((1,4),2,2,4)])[0],F(5,2))

    def test_inconsistent(self):
        for p in [([],0,1,0),([1],-1,1,0),([2],0,1,2),([1,2],1,4,1)]:
            with self.assertRaises(ValueError):
                maximize(p)
        with self.assertRaises(ValueError):
            maximize(((1,),1,3,2),base=1)

    def test_event_budget(self):
        # Ties occur exactly at a threshold and when two marginal lines cross.
        for h in range(1,7):
            for v in [(0,1,2,3),(-7,0,0,9),(0,2,7,9)]:
                for s in range(4*h+1):
                    p=[(v,0,h,s)]
                    x,d,it=top(p)
                    self.assertLessEqual(it,events_bound(p))
                    a,b=evaluate(p,d)
                    self.assertEqual(a,x*b)


class OneHot(unittest.TestCase):
    def test_transcendentals(self):
        # A separate high precision library checks the directed integer recurrence.
        with localcontext() as ctx:
            ctx.prec=200
            for tau in (1,3,64,256,1024,4096):
                w=Weights(tau,16384)
                for d in [0,1,2,8,9,97,193,800,2401,4096,8192,16384]:
                    z=(-D(d)/tau).exp()*w.unit
                    self.assertLessEqual(w.lo[d],z)
                    self.assertGreaterEqual(w.hi[d],z)

    def test_sharp_margins(self):
        # Replace the weight table with exact geometric integers.
        # For fixed counts only, every unordered histogram through size six.
        w=Weights(1,4)
        w.lo=w.hi=[2**(4-d) for d in range(5)]
        reach=0
        for n in range(1,7):
            for a in range(n+1):
                for b in range(n-a+1):
                    counts=[a,b,n-a-b]
                    for s in range(n,3*n+1):
                        l,u=bounds(w,counts,1,3,s)
                        ys=[]
                        for d in feasible((range(n),1,3,s)):
                            z=[w.lo[j] for j in d]
                            ys.append((sum(z[:a]),sum(z[a:a+b]),sum(z[a+b:])))
                        for i,j in I.permutations(range(3),2):
                            self.assertEqual(min(y[i]-y[j] for y in ys),l[i]-u[j])
                            reach+=1
        self.assertGreater(reach,4000)

    def test_sandwich(self):
        w=Weights(512,80)
        for s in range(60,701):
            counts=[2,4,0,4]
            l,u=bounds(w,counts,6,70,s)
            a,b=bounds(w,counts,6,70)
            self.assertTrue(all(a[j]<=l[j]<=u[j]<=b[j] for j in range(4)))

    def test_winner(self):
        self.assertIsNone(winner([1,2],[2,3]))
        self.assertEqual(winner([2,10,7],[9,12,8]),1)
        self.assertIsNone(winner([0,0,0],[1,1,1]))
        with self.assertRaises(ValueError):
            winner([3],[2])

    def test_invalid(self):
        w=Weights(3,4)
        for args in [([0],0,2,None),([1,-1],0,2,1),([1],0,5,1),([1],1,4,0),([2],1,4,9)]:
            with self.assertRaises(ValueError):
                bounds(w,*args)
        with self.assertRaises(ValueError):
            Weights(0)

    def test_low_precision_abstains(self):
        a=Weights(4096,2,bits=8)
        b=Weights(4096,2)
        self.assertIsNone(winner(a.lo[:2],a.hi[:2]))
        self.assertEqual(winner(b.lo[:2],b.hi[:2]),0)


if __name__=='__main__':
    unittest.main(verbosity=2)
