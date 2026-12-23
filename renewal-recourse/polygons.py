# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Rational polygon audit of the bridge construction, using the standard library.

Coordinates are (U,V+s). Each polygon contributes a signed constant density.
Cut loads are piecewise quadratic. The test checks every real cut for a finite
list of rational slacks, including possible stationary points between knots.
"""
from collections import Counter
from fractions import Fraction as F
import json
import random
import sys


def clip(poly, axis, bound, above=False):
    """Clip by one coordinate half-space."""
    out = []
    for a,b in zip(poly,poly[1:]+poly[:1]):
        first = (a[axis] >= bound) if above else (a[axis] <= bound)
        second = (b[axis] >= bound) if above else (b[axis] <= bound)
        if first:
            out.append(a)
        if first != second:
            t = (bound-a[axis])/(b[axis]-a[axis])
            out.append(tuple(x+t*(y-x) for x,y in zip(a,b)))
    return out


def area(poly):
    return abs(sum((x*v-y*u for (x,y),(u,v) in
                    zip(poly,poly[1:]+poly[:1])),F(0)))/2


def shapes(s,p):
    length = (1+s)/p
    half = length**2/2
    for i in range(p):
        a,b = length*i,length*(i+1)
        triangle = [(a,a),(a,b),(b,b)]
        yield 1,clip(clip(triangle,1,s,True),0,F(1))
    for i in range(1,p):
        a,b = length*(i-1),length*i
        yield 1,[(a,b),(b,b),(b,b+length)]
        # Affine image of the adjustment triangle. Derive the third vertex
        # from the two endpoint cases for the displacement parameter.
        if s < half:
            d = length/(p+1)
            apex = (b-i*d,b+length-(i+1)*d)
        else:
            d = length/(p-1)
            apex = (a+(i-1)*d,b+i*d)
        change = [(a,b),(b,b+length),apex]
        weight = (s-half)/area(change)
        if abs(weight)>1:
            raise ArithmeticError('adjustment')
        yield weight,change


def density(items,x,y):
    total = F(0)
    for mass,poly in items:
        signs = set()
        for (a,b),(u,v) in zip(poly,poly[1:]+poly[:1]):
            z = (u-a)*(y-b)-(v-b)*(x-a)
            if z:
                signs.add(z>0)
            elif (a,b)!=(u,v):
                return None  # skip points on a boundary line
        if len(signs) == 1:
            total += mass
    return total


def audit(case,s,stats,rng):
    obj = case(s)
    # A direct scan avoids any minimizer-rounding formula.
    target = min(i*s+(1+s)**2/(2*(i+1))-s*s for i in range(1+int(1/s)))
    items = list(shapes(s,obj.p))
    total = sum(mass*area(poly) for mass,poly in items)
    if total != target or total != obj.R:
        raise ArithmeticError('retained mass')
    stats['slacks'] += 1
    stats['cells'] += obj.p
    knots = sorted({x for _,poly in items for v in poly for x in v}|{s,F(1)})
    def load(t):
        left,right = [sum(mass*area(clip(poly,axis,t)) for mass,poly in items)
                      for axis in (0,1)]
        if t<=1 and obj.cdf(t) != t-left:
            raise ArithmeticError(('left CDF',s,t))
        if t>=s and obj.cdf(1+s-t) != 1+s-t-(total-right):
            raise ArithmeticError(('reflected CDF',s,t))
        stats['section_pairs'] += 1
        return left-right
    for x,y in zip(knots,knots[1:]):
        # On each open interval both areas are quadratic by polygon clipping.
        left,mid,right = load(x),load((x+y)/2),load(y)
        if max(left,mid,right)>s or min(left,mid,right)<0:
            raise ArithmeticError(('capacity',s,x,y))
        if s<=x<y<=1:
            stats['cut_intervals'] += 1
            # f(u) = A u^2+B u+left where u=(t-x)/(y-x).
            A = 2*(left+right-2*mid)
            B = right-left-A
            if A<0 and 0 < B < -2*A and left-B*B/(4*A)>s:
                raise ArithmeticError(('interior maximum',s,x,y))
    for _ in range(100):
        u = F(rng.randrange(10007),10007)
        v = F(rng.randrange(10009),10009)
        expected = density(items,u,v+s)
        if expected is None:
            continue
        if expected!=obj.keep(u,v) or not 0<=expected<=1:
            raise ArithmeticError(('density',s,u,v,expected))
        stats['interior_points'] += 1


if __name__=='__main__':
    if len(sys.argv)>1:
        sys.path.insert(0,sys.argv[1])
    from continuous import Bridge
    out = Counter()
    generator = random.Random(45713)
    for s in sorted({F(i,40) for i in range(1,40)} |
                    {F(1,i) for i in (11,19,31,47,71,89,110,137,200,301,500)}):
        audit(Bridge,s,out,generator)
    print(json.dumps(out,indent=2,sort_keys=True))
