"""Certify an advantage over every translation eigenvector with rational bounds."""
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


if __name__ == "__main__":
    for start in [14,29]:
        gaps = [compare(n) for n in range(start,100,2)]
        print(f"start {start}: {len(gaps)} exact comparisons, "
              f"minimum certified scaled margin above {int(min(gaps)*10000)/10000:.4f}")
    # Constant bounds used for all n >= 100.
    gap = Q(98,100)*(Q(6,7)**2/2-Q(6,7)**4/(24*100**2))
    loss = Q(16,98)+Q(8,100*98)+Q(100,12)*(Q(8*101,100*98))**3
    check(gap > Q(35,100) and loss < Q(18,100))
    print("Analytic tail constants checked by rational arithmetic.")
