"""Generate vector charts in pict2e. Run from the project root."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import log10, sqrt
from pathlib import Path
from envelope import optimal_allocation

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


draw = []
for x, text in [(0,".01"),(.5,".1"),(1,"1")]:
    label(48+360*x,24,"$"+text+"$")
label(228,8,r"Concurrence cap $c$")
for j in range(5):
    grid(48,408,148-28*j,("$1$" if not j else "$10^{-"+str(j)+"}$"))
label(48,166,r"Gain divided by $\epsilon$","[l]")
for i,(name,ink) in enumerate([("Axial example",BLUE),("Isotropic optimum",RED)]):
    left=180+115*i
    line(point(left,166),point(left+15,166),ink)
    label(left+19,166,name,"[l]")
curves=[[],[]]
for j in range(201):
    c = 10**(-2+j/100)
    eps = c*c/4
    s = c/(1+2*c)
    u = min(s,eps/s)
    h = lambda t: sqrt((1-c*c)*(s+t)**2+c*c*(1-s)**2)
    values = [s*(u+h(0)-h(u))/2, optimal_allocation(c,eps)[0]]
    for curve,g in zip(curves,values):
        curve.append((48+360*j/200,148+28*log10(g/eps)))
for curve, ink in zip(curves,[BLUE,RED]):
    series(curve,ink)
save("scale_plot",r"Gain per unit budget along $\epsilon=c^2/4$ on logarithmic axes. The three-flag example uses $p=s=c/(1+2c)$. Its gain is a lower bound on the general optimum. The other curve optimizes all depolarizing devices at each cap.")

draw = []
label(113,167,r"$10^3(D_A-D_B)$")
label(341,167,r"$10^3(D_A-D_B(C))$")
for y in [-10,-5,0,5]:
    grid(29,204,118+6.1*y,"$"+str(y)+"$",y==0)
for y in [-.5,0,.5,1]:
    grid(251,426,82+68*y,"$"+f"{y:g}"+"$",y==0)
for i in range(4):
    label(29+i*175/3,24,"$"+f"{.76+.08*i:.2f}"+"$")
    label(251+i*175/3,24,"$"+f"{.25*i:g}"+"$")
label(116,8,r"Visibility $v$")
label(339,8,r"Probe concurrence $C$")
v_points = [.76,.8,49/60,.9,1]
def gap(v):
    return 1000*(5*v/16-max(.25,(3*v-.45)/8))
series([(29+(v-.76)*175/.24,118+6.1*gap(v)) for v in v_points],BLUE)
for v in v_points[1:-1]:
    draw.append(r"\put"+point(29+(v-.76)*175/.24,118+6.1*gap(v))+r"{\circle*{3.3}}%")
def fixed(c):
    t = sqrt(1-c*c)
    return (sqrt(3.24-.8684*t*t)+max(.3,.46*t))/8
def right(c):
    value = 5*(.9+sqrt(113/50))/48-fixed(c)
    return (251+175*c/.75,82+68000*value)
series([right(.75*j/175) for j in range(176)],RED)
for c in [0,sqrt(584/2171),.75]:
    draw.append(r"\put"+point(*right(c))+r"{\circle*{3.3}}%")
save("memory_plot",r"Left, full cap at $\epsilon=9/80$. The signed gap crosses zero at $v=.8$ and $v=.9$. Right, $c=.75$, $v=.9$, $\epsilon=.15$. Hold the optimal transfer for $B$ fixed and vary the probe. The horizontal zero line compares to the optimized $A$. Minimizing the plotted gap selects the interior point. The vertical scales differ.")
