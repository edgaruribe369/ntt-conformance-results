"""Draw the two theoretical panels with pict2e."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F


def gain(k, x):
    u = min(x, F((k - 1)//2, k))
    j = int(k*u)
    knots = [F(i*(k - 1 - i), k*k) for i in (j, j+1)]
    return knots[0]+(k*u-j)*(knots[1]-knots[0])


def label(x, y, txt, where=""):
    print(rf"\put({x},{y}){{\makebox(0,0){where}{{{txt}}}}}%")


def line(ink, start, end, width=1.3):
    print(r"{\color{"+ink+r"}\linethickness{"+str(width)+r"pt}\Line"+start+end+"}%")


print(r"""\small
\definecolor{ocean}{rgb}{.01,.29,.45}
\definecolor{rust}{rgb}{.79,.28,.05}
\definecolor{pine}{rgb}{.04,.42,.29}
\definecolor{grid}{gray}{.82}
\setlength{\unitlength}{1pt}
\begin{picture}(440,167)%""")
for i, x0 in enumerate((36, 259)):
    for j in range(5):
        x = x0 + 44*j
        label(x, 21, "$"+str(j/8).lstrip("0")+"$" if j else "$0$")
    label(x0+88, 5, r"TV budget $\epsilon$")
    for j in range(3):
        y = 34+49*j
        label(x0-5, y, "$"+(str((j if i else j+4)/(8 if i else 16)).lstrip('0') if j or not i else '0')+"$", "[r]")
        line('grid', f'({x0},{y})', f'({x0+176},{y})', .5)
    data = ([('ocean', '$A$', lambda x: F(5,16)), ('rust', '$B$', lambda x: F(3,8)-min(x/2,F(1,8)))]
            if i == 0 else [('ocean', '$d=2$', lambda x: gain(4,x)), ('rust', '$d=3$', lambda x: gain(9,x)),
                            ('pine', 'all', lambda x: x*(1-x))])
    for k,(ink,name,f) in enumerate(data):
        x1 = x0+(64*k+37 if not i else 68*k)
        line(ink, f'({x1},152)', f'({x1+13},152)', 1.6)
        label(x1+17,152,name,"[l]")
        prev = None
        for j in range(73):
            t = F(j,144)
            y = float(f(t))
            y = 34+(y*392 if i else (y-.25)*784)
            point = f"({x0+float(t)*352:.3f},{y:.3f})"
            if prev:
                line(ink, prev, point)
            prev = point
print(r"\end{picture}")
