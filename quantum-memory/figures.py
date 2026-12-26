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


from math import comb


def binomial(n, t, f):
    return sum(comb(n, j)*t**j*(1-t)**(n-j)*f(j) for j in range(n+1))


draw = [header]
amplitude = lambda j: sqrt(j/5)
perfect = lambda j: float(j >= 3)
for x0, name in [(25, r"Survivors $j$"), (254, r"Survival probability $t$")]:
    label(x0+85, 6, name)
    for j in range(5):
        grid(x0, x0+170, 36+26*j, ["0", ".25", ".50", ".75", "1"][j], not j)
    for j in range(6 if x0 == 25 else 5):
        x = x0+(34*j if x0 == 25 else 42.5*j)
        label(x, 24, str(j) if x0 == 25 else ["0", ".25", ".50", ".75", "1"][j])
    line(point(x0, 36), point(x0, 140), "zero", .65)
for color, mark, f in [(BLUE, r"\circle*{5}", amplitude), (RED, r"\circle{7}", perfect)]:
    for j in range(6):
        draw.append(r"{\color{"+color+r"}\put"+point(25+34*j, 36+104*f(j))+"{"+mark+"}}%")
    series([(254+170*i/100, 36+104*binomial(5, i/100, f)) for i in range(101)],color)
    draw.append(r"{\color{"+color+r"}\put"+point(339, 36+104*binomial(5,.5,f))+"{"+mark+"}}%")
for x, color, desc, mark in [(70, BLUE, "Single excitation", r"\circle*{5}"),
                             (246, RED, "Five-qubit perfect code", r"\circle{7}")]:
    line(point(x, 168), point(x+24, 168), color)
    draw.append(r"{\color{"+color+r"}\put"+point(x+12, 168)+"{"+mark+"}}%")
    label(x+31, 168, desc, "[l]")
label(110, 153, r"Pattern amplitude $\eta_S$")
label(339, 153, r"Mean amplitude $\mathbb E\eta_S$")
draw.append(r"""\end{picture}
\caption{Five carriers and two objectives. At left the perfect code
gives a full unit on any three survivors and zero on two. The single
excitation gives $\sqrt{2/5}$ on two. At right the exact binomial
average favors different encodings at $t=.5$ and $t=.75$. Only the
two displayed codes are compared above the proven optimality range.}
\label{fig:survival}
\end{figure}""")
Path("paper/survival.tex").write_text("\n".join(draw)+"\n", encoding="utf-8")
