"""Independent enumerations, witness checks and data invariants."""
import csv
from itertools import combinations, combinations_with_replacement
from math import comb
from fractions import Fraction as Q
import unittest
import risk
from source import aggregate, ROOT
from study import W


def layouts(n, b, a=0):
    if a == n+1:
        yield ()
    for x in range(a, n+1):
        for d in risk.degrees(x-a+1):
            if d+1 <= b:
                for suffix in layouts(n, b-d-1, x+1):
                    yield ((a,x,d),)+suffix


class Check(unittest.TestCase):
    def test_population_maxima(self):
        import extension as e
        previous=Q(1)
        for n in range(7,101):
            q=e.small(n)
            y=e.value(n,q)
            self.assertLessEqual(y,previous)
            previous=y
            self.assertEqual(sum(q.values()),1)
            self.assertEqual(sum(x*v for x,v in q.items()),n*e.P)
            self.assertEqual(sum(comb(x,2)*v for x,v in q.items()),comb(n,2)*e.P**2)
            p=risk.payoff(n,7)
            for x in range(n+1):
                self.assertLessEqual(p[x]*comb(n,2)*e.P**2,y*comb(x,2))
            if n in (7,8,12,24):
                v=((Q(1),n*e.P,comb(n,2)*e.P**2),)
                self.assertEqual(risk.bounds(p,((0,n,2),),v)[1][0],y)

    def test_extension_integer_witnesses(self):
        import extension as e
        self.assertEqual(e.independent(e.P),Q(1708349,5000000000000))
        self.assertEqual(e.coefficient(e.P,e.T),Q('0.0204838692894'))
        for n in (100,1000,10000,100000,1000000):
            q=e.witness(n,round(e.T*n))
            self.assertGreaterEqual(min(q.values()),0)
            self.assertEqual(sum(q.values()),1)
            self.assertEqual(sum(x*v for x,v in q.items()),n*e.P)
            self.assertEqual(sum(comb(x,2)*v for x,v in q.items()),comb(n,2)*e.P**2)
            diff=n*(e.value(n,q)-e.independent(e.P))-e.coefficient(e.P,e.T)
            self.assertLess(abs(diff),Q(1,20*n))

    def test_all_panels(self):
        for n in range(1,9):
            for r in range(1,n+1):
                panels = list(combinations(range(n),r))
                for k in range(1,r+1):
                    for x,f in enumerate(risk.payoff(n,r,k)):
                        hit = sum(sum(i>=x for i in p)<k for p in panels)
                        self.assertEqual(f, Q(hit,len(panels)))

    def test_first_difference(self):
        for n in range(2,10):
            for r in range(1,n+1):
                for k in range(1,r+1):
                    f = risk.payoff(n,r,k)
                    for x in range(n):
                        self.assertEqual(f[x+1]-f[x],
                          Q(r*comb(x,r-k)*comb(n-1-x,k-1),n*comb(n-1,r-1)))

    def test_inversion(self):
        for r in range(1,10):
            for k in range(1,r+1):
                h = r-k+1
                for x,f in enumerate(risk.payoff(11,r,k)):
                    self.assertEqual(f,sum((-1)**(j-h)*comb(j-1,h-1)*comb(r,j)
                                      *Q(comb(x,j),comb(11,j)) for j in range(h,r+1)))

    def test_guardrails(self):
        for n,r,k in [(0,1,1),(2,3,2),(4,3,0)]:
            with self.assertRaises(ValueError):
                risk.payoff(n,r,k)
        for layout in (((0,23,1),),((0,9,0),(10,24,2)),((0,4,2),(6,24,2))):
            with self.assertRaises(ValueError):
                risk.valid(layout,24)
        with self.assertRaises(ValueError):
            risk.bounds(W[0], ((0,24,2),), ((1,1,100),))

    def test_compressed_histories(self):
        for L in [((0,5,2),), ((0,2,1),(3,5,1))]:
            f = risk.payoff(5,4,2)
            for data in combinations_with_replacement(range(6),5):
                p = tuple(Q(data.count(i),5) for i in range(6))
                m = risk.summary(L,p)
                (lo,u),(hi,v) = risk.bounds(f,L,m)
                self.assertEqual(risk.summary(L,u),m)
                self.assertEqual(risk.summary(L,v),m)
                self.assertTrue(lo<=risk.dot(f,p)<=hi)

    def test_divided_differences(self):
        for d in (1,2):
            for nodes in combinations(range(9),d+2):
                p,q = risk.split(8,nodes)
                for j in range(d+1):
                    t = tuple(comb(i,j) for i in range(9))
                    self.assertEqual(risk.dot(p,t),risk.dot(q,t))
                self.assertGreaterEqual(risk.dot(range(9),p),1)

    def test_circuit_realizations(self):
        for b in (2,3,4,6,8,12,16):
            slope,L = risk.optimize(W,b)
            mu = Q(6,25)
            _,i,nodes = max(risk.costs(W)[0][k] for k in L)
            p,q = risk.split(24,nodes)
            w = mu/risk.dot(range(25),p)
            u,v = [tuple(x*w+(1-w)*(j==0) for j,x in enumerate(y)) for y in (p,q)]
            self.assertEqual(risk.summary(L,u),risk.summary(L,v))
            self.assertEqual(abs(risk.dot(W[i],u)-risk.dot(W[i],v)),mu*slope)

    def test_envelope_by_finite_histories(self):
        # At each available mean, enumerate every pair of matching 12-window
        # histories. An even site total suffices to attain the envelope.
        L = ((0,3,1),)
        f = risk.payoff(3,3)
        hull = risk.envelope(f,L)
        groups = {}
        for data in combinations_with_replacement(range(4),12):
            groups.setdefault(sum(data),[]).append(Q(sum(f[i] for i in data),12))
        for mass,v in groups.items():
            gap = risk.at(hull,Q(mass,12))
            self.assertLessEqual(max(v)-min(v),gap)
            if mass%2 == 0:
                self.assertEqual(max(v)-min(v),gap)

    def test_bellman_by_enumeration(self):
        work = tuple(risk.payoff(8,r) for r in (3,5))
        for b in range(2,10):
            for rare in (True,False):
                score,L = risk.optimize(work,b,rare)
                def direct(H):
                    return max(risk.at(h,Q(1)) if rare else max(y for _,y,_ in h)
                               for f in work for h in [risk.envelope(f,H)])
                self.assertEqual(score,min(map(direct,layouts(8,b))))
                self.assertEqual(score,direct(L))

    def test_parity_cutoff(self):
        for n in range(3,13):
            workload = tuple(risk.payoff(n,r) for r in range(3,n+1,2))
            b = n+n%2
            self.assertEqual(risk.optimize(workload,b)[0],0)
            self.assertGreater(risk.optimize(workload,b-1)[0],0)

    def test_dual_certificates(self):
        for f,a in zip((*W,tuple(y-x for x,y in zip(W[0],W[2]))),
                       [Q(1,92),Q(1,132),Q(61,7866),Q(44,45885)]):
            self.assertTrue(all(t<=a*comb(x,2) for x,t in enumerate(f)))
            _,(v,_) = risk.bounds(f,((0,24,2),),((1,Q(6,25),Q(276,10000)),))
            self.assertEqual(v,a*Q(276,10000))

    def test_erasure(self):
        self.assertEqual(risk.erased((Q(1,5),Q(2,5)),Q(1,4)),(Q(3,20),Q(11,20)))
        with self.assertRaises(ValueError):
            risk.erased((0,1),2)

    def test_raw_grouping(self):
        a = ("gcp","X","us-west1",2023)
        self.assertEqual(aggregate([a,a,("gcp","X",None,2024),
                                   ("gcp","Y","xx",2024),("else","Z","us-west1",2024)]),
                         "year,asia,europe,us,blank,groups\n2023,0,0,1,1,1\n2024,0,0,0,0,1\n")

    def test_split_loss(self):
        f = risk.payoff(6,5)
        a = risk.envelope(f, ((0,6,2),))
        b = risk.envelope(f, ((0,6,1),))
        for eta in (Q(0),Q(1,5),Q(1)):
            for mu in range(7):
                width,z = risk.split_loss(a,b,eta,Q(mu))
                self.assertTrue(0<=z<=6*eta and 0<=mu-z<=6*(1-eta))
                self.assertGreaterEqual(width,(1-eta)*risk.at(a,mu)+eta*risk.at(b,mu))
                self.assertLessEqual(width,risk.at(b,mu))
                self.assertEqual(risk.split_loss(b,b,eta,Q(mu))[0],risk.at(b,mu))

    def test_monotone_queries(self):
        for nodes in combinations(range(7),4):
            p,q = risk.split(6,nodes)
            for u in (1,2,3):
                brute = max(abs(sum(sum(p[i:])-sum(q[i:]) for i in jumps))/u
                            for s in range(1,u+1) for jumps in combinations(range(1,7),s))
                self.assertEqual(brute,risk.monotone_loss(6,nodes,Q(1,u)))

    def test_data(self):
        with (ROOT/"footprint.csv").open() as f:
            rows = [list(map(int,r)) for r in list(csv.reader(f))[1:]]
        self.assertEqual(len(rows),103)
        self.assertEqual(sum(t[-1] for t in rows),491)
        self.assertEqual(sum(t[-1]*t[-2] for t in rows),98)
        self.assertTrue(all(0<=v<=8 for t in rows for v in t[1:4]))


if __name__=="__main__":
    unittest.main()
