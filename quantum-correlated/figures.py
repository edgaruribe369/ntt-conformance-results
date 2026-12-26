"""Generate vector charts in pict2e. Run from the project root."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt
from pathlib import Path

BLUE = "deep"
RED = "brick"
header = r"""\begin{figure}[htbp]
\centering\small
\definecolor{deep}{rgb}{.02,.29,.47}
\definecolor{brick}{rgb}{.76,.25,.04}
\definecolor{grid}{gray}{.82}
\definecolor{zero}{gray}{.45}
\setlength{\unitlength}{1pt}
\begin{picture}(436,180)%"""


def point(x, y):
    return f"({x:.3f},{y:.3f})"


def line(start, end, ink, width=1.45):
    draw.append(r"{\color{"+ink+r"}\linethickness{"+str(width)+r"pt}\Line"+start+end+"}%")


def label(x, y, text, align=""):
    draw.append(r"\put"+point(x,y)+r"{\makebox(0,0)"+align+"{"+text+"}}%")


def grid(left, right, y, text, zero=False):
    line(point(left,y),point(right,y),"zero" if zero else "grid",.65)
    label(left-6,y,text,"[r]")


def series(xy, ink):
    for a,b in zip(xy, xy[1:]):
        line(point(*a),point(*b),ink)


from math import cos, sin, pi, log10
from coherent import pentagon_grid


def dot(x, y, color, size=4):
    draw.append(r"{\color{"+color+r"}\put"+point(x, y)+r"{\circle*{"+str(size)+"}}}%")


def ycoord(h):
    return 33+(h-.63)*2900


draw = [header]
label(82, 167, r"\textbf{A.}\quad Adjacent survivors")
coords = [(82+55*cos(pi/2-i*2*pi/5), 88+55*sin(pi/2-i*2*pi/5)) for i in range(5)]
for i, (x, y) in enumerate(coords):
    line(point(x, y), point(*coords[(i+1)%5]), BLUE if i == 0 else "grid", 3 if i == 0 else 2)
for i, (x, y) in enumerate(coords):
    dot(x, y, BLUE if i <= 1 else "zero", 9)
    label(82+1.22*(x-82), 88+1.22*(y-88), "$"+str(i)+"$")
label(82, 92, r"$S_0=\{0,1\}$")
label(82, 77, r"$z_4,\ z_0,\ z_1$")
label(82, 8, "Visible edge labels")
label(321, 167, r"\textbf{B.}\quad Mean amplitude on the ring")
for y in [.63, .64, .65, .66, .67]:
    grid(212, 427, ycoord(y), f"{y:.2f}")
line(point(212, 33), point(212, 149), "zero", .65)
for y in [sqrt(2/5), 5**(-.25)]:
    line(point(212, ycoord(y)),point(427, ycoord(y)), RED, 1.)
data = [(5, .15, 1.6), (9, .08, 1.6), (17, .04, 1.4), (33, .02, 1.2), (65, .01, 1.)]
for L, delta, step in data:
    x = 213+211*(log10(L*L)-1.3)/2.4
    dot(x, ycoord(pentagon_grid(L, delta, step)), BLUE, 5)
    label(x, 23, r"\footnotesize "+str(L*L))
label(320, 7, "Levels per site (log scale)")
draw.append(r"""\end{picture}
\caption{The receiver of edge zero holds both copies of label $z_0$
and one copy of each neighboring label. In panel B, dots give five
finite Gaussian constructions. Horizontal lines mark the best single
excitation (lower) and the unrestricted supremum (upper).
The vertical scale starts at $.63$. Dots are evaluations of designs,
not maxima at the displayed dimensions.}
\label{fig:cycle}
\end{figure}""")
Path("paper/cycles.tex").write_text("\n".join(draw)+"\n", encoding="utf-8")
