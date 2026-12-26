"""Draw the four-qubit gap from the algebraic slope certificate."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from count_budget import coefficients

a,b,c,d,e,h3,h4 = [float(sum(k.bounds())/2) for k in coefficients()[2]]
eps = .063
s, w = 2*a+h3-h4, a-b+h3-h4
lo, hi = .31, .852


def gap(p):
    h = p*h3+(1-p)*h4
    x,y,z = min(p*a,(1-p)*b),min(p*a,(1-p)*c),min(p*d,(1-p)*e)
    return 10000*(min(z,eps)-min(x,eps)-min(y,eps)-h)/16


def coord(p,v):
    return f"({38+(p-lo)/(hi-lo)*374:.3f},{73+27*v:.3f})"


roots = [h4/(d-s), (eps-h4)/s, (eps-h4-b)/w, (e-b-h4)/(e+w)]
assert all(abs(gap(x))<1e-10 for x in roots)
points = sorted([lo,*roots,hi,eps/d,b/(a+b),1-eps/e])
assert all(-1.75 < gap(x)<2.5 for x in points)
print(r"""\small
\definecolor{win}{rgb}{.01,.29,.45}
\definecolor{loss}{rgb}{.78,.27,.05}
\setlength{\unitlength}{1pt}
\begin{picture}(440,162)%""")
for y in (-1,0,1,2):
    color = '.55' if y==0 else '.86'
    print(r"{\color[gray]{"+color+r"}\Line"+coord(lo,y)+coord(hi,y)+"}%")
    print(rf"\put(31,{73+27*y}){{\makebox(0,0)[r]{{${y}$}}}}%")
for p in (.32,.4,.5,.6,.7,.8,.85):
    print(r"\put"+coord(p,-2)+r"{\makebox(0,0){$"+str(p)[1:]+"$}}%")
for i, j in zip(points, points[1:]):
    ink = 'win' if gap((i+j)/2)>0 else 'loss'
    print(r"{\color{"+ink+r"}\linethickness{1.6pt}\Line"+coord(i,gap(i))+coord(j,gap(j))+"}%")
for p in roots:
    print(r"\put"+coord(p,0)+r"{\circle*{3.3}}%")
print(r"""\put(225,5){\makebox(0,0){Probability $p$ of measuring three qubits}}%
\put(37,149){\makebox(0,0)[l]{$10^4(D_A-D_B)$}}%
\put(114,114){\makebox(0,0){\color{win} $B$ closer}}%
\put(281,34){\makebox(0,0){\color{loss} $A$ closer}}%
\end{picture}""")
