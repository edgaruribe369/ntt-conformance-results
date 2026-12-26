"""Rational comparisons for both sides of the symmetry transition."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as Q
from math import factorial


def check(ok):
    if not ok:
        raise ArithmeticError("Translation comparison failed")


def poly(x, last):
    return sum((-1)**(i//2)*x**i/factorial(i)
               for i in range(last % 2, last+1, 2))


def atan(x, j):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(j+1))


# Machin formula, with outward bounds from the alternating series.
lo = Q(333, 106)
hi = Q(355, 113)
check(lo < 16*atan(Q(1,5), 7)-4*atan(Q(1,239), 2))
check(hi > 16*atan(Q(1,5), 6)-4*atan(Q(1,239), 3))


def compare(n):
    k = n-2
    j = 1 if n % 2 else 2
    eig_hi = n*(k*poly(j*lo/n, 8) + 4*poly(j*hi/n, 9))
    w1, w2 = (lo, hi) if n % 2 else (Q(0), Q(0))
    m = round((n+k*(w1+w2)/8)/2)
    check(0 < m < n)
    signs = [1]*m + [-1]*(n-m)
    D = [Q(2*(s+signs[(i+1) % n]), k) for i, s in enumerate(signs)]
    c1, c2 = (w1-sum(D))/n, (w2-sum(D))/n
    trial_lo = Q(0)
    for i in range(n):
        u = max(abs(D[i]+c1), abs(D[i]+c2))
        v = (D[i]+D[i-1])/2
        a, b = v+c1, v+c2
        t = Q(0) if a <= 0 <= b else min(abs(a), abs(b))
        check(u<1 and max(abs(a),abs(b))<1)
        trial_lo += k*poly(u,6) + 4*poly(t,7)
    check(trial_lo > eig_hi)
    return trial_lo-eig_hi


def below(n):
    k = n-2
    j = 1 if n % 2 else 2
    check(j*hi/n < Q(11,10))
    e = n*(k*(poly(j*hi/n,6)-1)+4*poly(j*lo/n,7))
    P = Q(1,4) if n in (12,25,27) else Q(1)
    if P < 1:
        check(Q(8*n,k)-e < 2*k*(Q(1,2)-Q(2,k))**2)
    if n == 7:
        check(Q(6404,1000)**2 > k*k + 16)
        check(n*(Q(6404,1000)-k)-e < Q(6,5))
    u = 8-Q(2,k)*(4*(1-P)*(4*(n-4)-4*P)/(k*k+4)-16*P/(k*k-2*P))
    gap = e-max(8-Q(8,k),u)
    check(gap > 0)
    return gap


def analytic():
    # Endpoints for the monotonic estimates in the proof.
    check(8 + Q(7,6)*Q(128,3)*Q(15,14)**3 < 70)
    check(Q(98,100)*(Q(6,7)**2/2-Q(6,7)**4/(24*100**2)) > Q(35,100))
    check(Q(16,98)+Q(70,98**2) < Q(18,100))
    for k,c,p in [(12,Q(3,5),Q(443,1000)),(27,Q(9,10),Q(21,100))]:
        check(k*p>2 and (k*p-2)**2 > 8+Q(35,k))
        check(1-2*p*p > c)
        g = Q(64,3*k*k)
        if k == 12:
            check((k+2)*g < 4*c)
        else:
            check(4*c > 1+Q(4,k)+Q(3,2)*(k+2)*g)


if __name__ == "__main__":
    analytic()
    for first in (6,7):
        stop = 14 if first == 6 else 29
        margins = {n: below(n) for n in range(first,stop,2)}
        large = {n: compare(n) for n in range(stop,100,2)}
        for label, cases in [("constant signs",margins),("two runs",large)]:
            n = min(cases,key=cases.get)
            print(label, len(cases), "checks, smallest bound at n",n,
                  "exceeds", int(cases[n]*10**6), "millionths")
    print("Rational endpoint tests passed.")
