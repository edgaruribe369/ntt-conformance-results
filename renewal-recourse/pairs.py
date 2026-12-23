# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent matching verification for two timing windows. Python 3.10+."""
from fractions import Fraction
from math import lcm, comb
from itertools import combinations_with_replacement, permutations


def maximum_separated(a,b,t,h):
    # Expand into N=lcm(a,b) equal-probability cells in each marginal.
    # Midpoints are scaled by 2N. One-to-one assignments give both marginals.
    n=lcm(a,b)
    x=[(2*i+1)*a for i in range(n)]
    y=[(2*i+1)*b+2*n*t for i in range(n)]
    edges=[[j for j in range(n) if abs(v-y[j])>=2*n*h] for v in x]
    right=[None]*n
    def augment(i,seen):
        for j in edges[i]:
            if j not in seen:
                seen.add(j)
                if right[j] is None or augment(right[j],seen):
                    right[j]=i
                    return True
        return False
    return Fraction(sum(augment(i,set()) for i in range(n)),n)


def unavoidable(a,b,t,h):
    return Fraction(max(0,min(t+b,h)-max(t,a-h)),b)


def independent(a,b,t,h):
    # Difference X−Y equals the sum of [0,a] and [0,b] uniforms shifted
    # by −(t+b). Use trapezoid distribution via inclusion-exclusion.
    def cdf(z):
        p=lambda u:max(u,0)**2
        w=z+t+b
        return Fraction(p(w)-p(w-a)-p(w-b)+p(w-a-b),2*a*b)
    return cdf(h)-cdf(-h)


def verify_continuous_map(a,b,t,h):
    # A fixed tie break at a−h in case the low/high regions overlap.
    left=min(t+b,max(t,a-h))
    right=min(t+b,max(left,h))
    q=Fraction(a,b)
    pieces=[(t,left,a-q*(left-t)), (left,right,q*(t+b-right)), (right,t+b,0)]
    ranges=[]
    for j,(u,v,offset) in enumerate(pieces):
        if u==v:
            continue
        end=offset+q*(v-u)
        ranges.append((offset,end))
        if j==0 and end-v<h:
            raise ValueError("low endpoint")
        if j==2 and u-offset<h:
            raise ValueError("high endpoint")
    x=0
    for start,end in sorted(ranges):
        if start!=x:
            raise ValueError("A has gap")
        x=end
    if x!=a or Fraction(right-left,b)!=unavoidable(a,b,t,h):
        raise ValueError("remaining mass")


def finite_check():
    # All three-atom multisets with ties. Compare to exhaustive assignments.
    profiles=list(combinations_with_replacement(range(5),3))
    count=0
    for x in profiles:
        for y in profiles:
            for h in range(1,6):
                matched=min(sum(abs(a-b)<h for a,b in zip(x,p)) for p in permutations(y))
                cut=max([0]+[sum(u<=a<=v for a in x)+sum(v-h<b<u+h for b in y)-3
                              for u in x for v in x if u<=v])
                if cut!=matched:
                    raise ArithmeticError((x,y,h,cut,matched))
                count+=1
    print("Finite nonuniform comparisons:",count)


def main():
    finite_check()
    count=0
    for a in range(1,9):
        for b in range(a,9):
            for t in range(-b-2,a+3):
                for h in range(1,11):
                    count+=1
                    verify_continuous_map(a,b,t,h)
                    if 1-maximum_separated(a,b,t,h)!=unavoidable(a,b,t,h):
                        raise ArithmeticError((a,b,t,h))
    print("Continuous endpoint and independent matching checks:",count)
    print("A=[0,3), B=[0,6), h=2. Minimum, independent:",
          1-maximum_separated(3,6,0,2),independent(3,6,0,2))
    below=sum(comb(60,i)*5**(60-i) for i in range(12))
    print("Fixed interval tail:",float(1-Fraction(below,6**60)))


if __name__=="__main__":
    main()
