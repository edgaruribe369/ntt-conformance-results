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


def save(name, caption):
    body = "\n".join([header,*draw,r"\end{picture}",r"\caption{"+caption+"}",r"\end{figure}",""])
    Path("paper",name+".tex").write_text(body)


def circle(x,y,color,open_dot=False):
    fill = "" if open_dot else "*"
    draw.append(r"{\color{"+color+r"}\put"+point(x,y)+r"{\circle"+fill+r"{4.2}}}%")


draw = []
for h in range(5):
    grid(43,395,28+h*29,"$"+("%.3f"%(h*.025) if h else "0")+"$")
    label(43+88*h,17,"$%g$"%(h/2))
label(219,1,r"Budget divided by cap $\epsilon/c$")
label(43,166,r"Limiting gain divided by $c$","[l]")
for m, color, desc in [(1,RED,"k=2"),(2,BLUE,r"k=3,4")]:
    def value(t):
        return (.5*sqrt(m)+m*t-sqrt(m*m*t*t+.25*m))/8
    series([(43+352*i/128,28+1160*value(i/64)) for i in range(129)],color)
    label(401,28+1160*value(2),"$"+desc+"$","[l]")
    for h in range(1,5):
        circle(43+88*h,28+1160*value(h/2),color)
save("crossover",r"At $d=4$ and $p=1/2$, the limiting $G(c,tc)/c$ from Theorem~\ref{th:cross} changes when a third reference level becomes available. The fourth level adds no first-order benefit in this family. At a fixed positive budget the limiting coefficients are $1/16$ and $\sqrt2/16$. The points mark evaluations of the formula.")

draw = []
for i, v in enumerate([.24,.26,.28,.30,.32]):
    grid(45,415,32+27*i,"$%.2f$"%v)
for i in range(5):
    label(45+92.5*i,17,"$%g$"%(i/4))
label(230,1,r"Fixed flag budget $\epsilon$")
label(45,166,r"Qubit coefficient $\lim_{c\downarrow0}W_c(\epsilon)/c^2$","[l]")
def xy(e,v):
    return 45+370*e,32+1350*(v-.24)
series([xy(.006,.25+.006/8),xy(.5,5/16),xy(1,5/16)],BLUE)
circle(*xy(0,.25),BLUE,True)
for e in [.05,.125,.25,.375,.50,.625,.75,.875,1]:
    x = .96*min(e,.5)
    s = .008
    t = (1-s)/2
    p = (1-x)*(1-s)*s/(2*(t*t+s-s*s))
    assert x+p*s < e and 1-2*p-2*x > 2*p*(t-s)
    circle(*xy(e,3*x/8+p*(t*t/(2*s)+s/4)),RED)
label(260,54,r"Four-branch lower bounds","[l]")
circle(251,54,RED)
save("constant",r"Sharp qubit coefficient for fixed positive budgets. The open circle is the right limit as $\epsilon\downarrow0$. At zero budget the coefficient is zero, outside this vertical range. The dots are analytic lower coefficients at $s=.008$, $x=.96\min(\epsilon,1/2)$, prior to the final two limits in the construction.")
