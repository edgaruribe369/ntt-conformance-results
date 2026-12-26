"""Exact results for all mixture probabilities p and TV budgets epsilon.

Python 3.9+, standard library only. All coefficients are in Q(sqrt(3),sqrt(13)).
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

DEN = 10**45
RAD = (1, 3, 13, 39)
LOW = tuple(isqrt(i*DEN**2) for i in RAD)


def check(condition):
    if not condition:
        raise ArithmeticError("certificate failed")


@dataclass(frozen=True)
class K:
    """Coefficients in the basis 1, sqrt(3), sqrt(13), sqrt(39)."""
    v: tuple

    def __add__(self, other):
        return K(tuple(a+b for a,b in zip(self.v, lift(other).v)))

    __radd__ = __add__

    def __neg__(self):
        return K(tuple(-a for a in self.v))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, K):
            return K(tuple(a*other for a in self.v))
        out = [F(0)]*4
        for i,a in enumerate(self.v):
            for j,b in enumerate(other.v):
                out[i^j] += a*b*RAD[i&j]
        return K(tuple(out))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = lift(other)
        result = self
        for bit in (1,2):
            conj = K(tuple(-a if i&bit else a for i,a in enumerate(y.v)))
            y = y*conj
            result = result*conj
        check(all(c == 0 for c in y.v[1:]) and y.v[0] != 0)
        return result*(1/y.v[0])

    def bounds(self):
        lo = hi = self.v[0]
        for a,z in zip(self.v[1:], LOW[1:]):
            lo += (a*z+min(a,0))/DEN
            hi += (a*z+max(a,0))/DEN
        return lo, hi

    def __lt__(self, other):
        x = self - other
        if not any(x.v):
            return False
        lo,hi = x.bounds()
        check(hi < 0 or lo > 0)
        return hi < 0


def lift(x):
    return x if isinstance(x,K) else K((F(x),F(0),F(0),F(0)))


Z = lift(0)
R3, R13 = (K(tuple(F(i == j) for i in range(4))) for j in (1,2))


def slopes(n,p,bias):
    """16 successive slopes of the optimized row power minus test size."""
    out = [Z]*16
    for word in product((0,1),repeat=n):
        weight = prod((p,1-p)[j] for j in word)
        scores = [prod(1+s*bias[j] for s,j in zip(signs,word))
                  for signs in product((-1,1),repeat=n)]
        scores = sorted(scores*(2**(4-n)),reverse=True)
        for i,z in enumerate(scores):
            out[i] += (z-1)*weight
    check(sum(out)==Z and all(not a<b for a,b in zip(out,out[1:])))
    return out


def extrema(u):
    return sum(max(x,Z) for x in u)/16


def coefficients():
    A = [slopes(n,F(1,2),[lift(F(4,15)),lift(F(12,15))]) for n in (3,4)]
    B = [slopes(n,F(4,5),[R3*4/15,R13*4/15]) for n in (3,4)]
    for u,v,k in [(A[0],A[1],4),(B[0],B[1],5)]:
        check(u[5] > Z > u[6] and v[k-1] > Z > v[k])
        check(u[4]==u[5])
    a,b,c,d,e = A[0][5],-A[1][4],-A[1][5],B[0][5],-B[1][5]
    check(Z < a < b < d < c < e)
    h3,h4 = [(extrema(v)-extrema(u))*16 for u,v in zip(A,B)]
    check(Z < h3 < h4)
    return A,B,(a,b,c,d,e,h3,h4)


def interval(x):
    n = 10**15
    def fmt(i):
        d,r = divmod(abs(i),n)
        return ('-' if i<0 else '')+f'{d}.{r:015d}'
    lo,hi = x.bounds()
    a,b = (lo*n)//1,-((-hi*n)//1)
    check(b-a <= 2)
    return '['+fmt(a)+', '+fmt(b)+']'


def report(name,x):
    print(name, interval(x))


def cost(rows,p,t):
    """Fixed transfer t from four to three. p and t must be field elements."""
    u,v = rows
    return (sum(max(Z,p*x-t) for x in u)
            +sum(max(Z,(1-p)*x+t) for x in v))/16


def main():
    A,B,values = coefficients()
    a,b,c,d,e,h3,h4 = values
    check(A[0][3] == lift(F(2518,3375)) and A[0][3] > b)
    for k,x in zip(['a','b','c','d','e','h3','h4'],values):
        report(k,x)
        print('  basis',*(str(j) for j in x.v))
    s = 2*a+h3-h4
    t = a-b+h3-h4
    u = h3-h4-b-c
    P = e/(d+e)
    X,Y = b/(a+b),c/(a+c)
    L,U = h4/(d-s),(e-b-h4)/(e+t)
    check(Z < s < d and -e < t < Z and u < -e)
    check(Z < L < P < X < U < Y < lift(1))
    for name,x in [('p_low',L),('p_peak',P),('p_x',X),('p_high',U),('p_y',Y),
                   ('r_low',L*d),('r_high',(1-U)*e),('r_x',h4+s*X),
                   ('peak saturation',d*P),('peak gap',(d*P-h4-s*P)/16)]:
        report(name,x)
    eps = lift(F(63,1000))
    p1,p2 = (eps-h4)/s,(eps-b-h4)/t
    check((1-U)*e < L*d < eps < h4+s*X and L < p1 < X < p2 < U)
    report('p1 at epsilon=.063',p1)
    report('p2 at epsilon=.063',p2)
    for i,sgn in [(40,1),(70,-1),(83,1)]:
        p=lift(F(i,100))
        x,y,z = min(a*p,(1-p)*b),min(a*p,(1-p)*c),min(d*p,(1-p)*e)
        delta = (min(z,eps)-min(x,eps)-min(y,eps)-p*h3-(1-p)*h4)/16
        check(sgn*delta > lift(F(4,10**5)))
        report(f'gap at p={i}/100 and epsilon=.063',delta)
    half=lift(F(1,2))
    r=h4+s*half
    check(half < P and a*half < r < d*half)
    print('Equal counts')
    for i,rows in enumerate([A,B]):
        print('AB'[i])
        sat = (a,d)[i]*half
        for label,value in [('matched',cost(rows,half,Z)),('saturation',sat),
                            ('free',cost(rows,half,sat))]:
            report(label,value)
    report('equal-count crossing',r)
    report('first plateau right endpoint',b*half)
    report('equal-count minimum gap',-(h3+h4+a)/32)
    # Test constrained minimization by enumerating every scalar hinge.
    trials = 0
    for p in [L,P,X,U,Y,p1,p2]+[lift(F(i,10)) for i in range(11)]:
        forms = [[min(p*a,(1-p)*b),min(p*a,(1-p)*c)],[min(p*d,(1-p)*e)]]
        for rows,kinks in zip([A,B],forms):
            left,right=rows
            hinges = [p*x for x in left]+[-(1-p)*x for x in right]
            for budget in [Z,eps,half,lift(1),*kinks]:
                lo,hi=max(-budget,-p),min(budget,1-p)
                candidates = [lo,hi]+[v for v in hinges if lo < v < hi]
                brute = min(cost(rows,p,v) for v in candidates)
                guess = cost(rows,p,Z)-sum(min(k,budget) for k in kinks)/16
                check(guess == brute)
                trials += 1
    print(trials,'exact hinge cross-checks passed')


if __name__ == '__main__':
    main()
