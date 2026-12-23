"""Construct the nearest parity mixture for the two-state model (exact masses)."""
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm, prod
from random import Random
import unittest
from audit import B


def draw(law, rng):
    """Draw a categorical outcome from nonnegative rational weights."""
    scale=lcm(*(p.denominator for _,p in law))
    x=rng.randrange(scale)
    for label,p in law:
        x-=p.numerator*(scale//p.denominator)
        if x<0:
            return label
    raise ArithmeticError("bad categorical weights")


def size_law(d,t):
    c=Q(2,2**d)
    return [(0,(1-c)/B(d,t))]+[(j,c*comb(d,j)*t**j/B(d,t)) for j in range(1,d+1)]


def components(d,m,a,p):
    if not (d>=2 and m>=1 and 0<=a<=1 and 0<=p<=1 and B(d,a)<=1):
        raise ValueError("require d>=2,m>=1,p in [0,1], and subcritical a")
    A=B(d,Q(1))**m
    x=(1-p)*B(d,a)**m
    delta=max(Q(0),x+p*A-1)/A
    y=(p-delta)*A
    return [(a,x),(Q(1),y),(None,1-x-y)],delta


def rule(d,m,a,p,rng):
    """Return an independent sign and a tuple of input positions, indexed from zero."""
    law,_=components(d,m,Q(a),Q(p))
    t=draw(law,rng)
    if t is None:
        return rng.choice((-1,1)),()
    choices=size_law(d,t)
    sign=1
    indices=[]
    for b in range(m):
        j=draw(choices,rng)
        if j:
            sign=-sign
            indices.extend(rng.sample(range(b*d,(b+1)*d),j))
    return sign,tuple(indices)


def apply(signed_subset,x):
    sign,subset=signed_subset
    return sign*prod(x[i] for i in subset)


class SamplerTest(unittest.TestCase):
    def test_exact_compiled_law(self):
        for d,m in [(2,2),(3,2),(4,3)]:
            for a,p in product((Q(0),Q(1,2*d)),(Q(0),Q(1,10**6),Q(1,3),Q(1))):
                terms,L=components(d,m,a,p)
                self.assertEqual(sum(w for _,w in terms),1)
                self.assertGreaterEqual(min(w for _,w in terms),0)
                for t,_ in terms[:2]:
                    self.assertEqual(sum(w for _,w in size_law(d,t)),1)
                for js in product(range(d+1),repeat=m):
                    # Weight of one particular subset with these block sizes.
                    value=sum(mass*prod(dict(size_law(d,t))[j]/comb(d,j)
                                        for j in js) for t,mass in terms[:2])
                    c=Q(2,2**d)
                    target=prod(c if j else 1-c for j in js)*((1-p)*a**sum(js)+p-L)
                    self.assertEqual(value,target)

    def test_draw(self):
        rng=Random(206208)
        for m in (2,16,32):
            for _ in range(12):
                chosen=rule(3,m,Q(1,5),Q(1,10**6),rng)
                mask=chosen[1]
                self.assertEqual(len(mask),len(set(mask)))
                self.assertIn(apply(chosen,[1,-1,1]*m),(-1,1))

    def test_scope(self):
        with self.assertRaises(ValueError):
            rule(3,2,Q(1,2),Q(0),Random(1))


if __name__=="__main__":
    unittest.main(verbosity=2)
