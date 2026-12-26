"""Generate vector charts in pict2e. Run from the project root."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import log10, pi
from encoder import pick, eigen_gain
from solver import PI, R, branches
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


def dot(x, y, ink, size=4):
    draw.append(r"\put"+point(x,y)+r"{{\color{"+ink+r"}\circle*{"+str(size)+"}}}%")


def save(name, caption):
    draw.extend([r"\end{picture}",r"\caption{"+caption+"}",r"\label{fig:"+name+"}",r"\end{figure}"])
    Path("paper/"+name+".tex").write_text("\n".join(draw)+"\n", encoding="utf-8")


draw = [header]
for left,lo,hi,onset,ticks,step,color,title in [
    (27,6,40,14,[6,14,22,30,40],.4,BLUE,"Even rings"),
    (258,5,45,29,[5,13,21,29,37,45],.03,RED,"Odd rings")
]:
    def x(n):
        return left+173*(n-lo)/(hi-lo)

    def y(value):
        return 33+24*value/step

    label(left+86.5,168,r"\textbf{"+title+"}")
    for i in range(6):
        grid(left,left+173,y(i*step),f"{i*step:g}",i==0)
    for tick in ticks:
        label(x(tick),21,str(tick))
    label(left+86.5,5,r"Ring length $n$")
    points = [(x(n),y(pick(n)[1]-eigen_gain(n))) for n in range(lo,hi+1,2)]
    series(points,color)
    for i,(px,py) in enumerate(points):
        dot(px,py,color,6 if lo+2*i==onset else 3.1)
    tag_y = 93
    tag_x = x(onset)-12
    line(point(tag_x,tag_y-8),point(x(onset),points[(onset-lo)//2][1]+5),"zero",.6)
    label(tag_x,tag_y,"$n="+str(onset)+"$")
save("onset", r"Gain $D_n-F_{\rm eig}$ on the scaled objective of Section~\ref{sec:diagonal}. "
     r"The first strict gain occurs at the large dot in each panel. "
     r"The vertical scales differ. Lines connect the discrete values to guide the eye.")


draw = [header]
def xpos(n):
    return 24+396*log10(n/28)/log10(20000/28)


def ypos(e):
    return 32+14.6*e


for i in range(0,9,2):
    grid(24,420,ypos(i),str(i),i==0)
for n,tick in [(30,"30"),(100,"100"),(300,"300"),(1000,"1,000"),(3000,"3,000"),(10000,"10,000"),(20000,"20,000")]:
    label(xpos(n),20,tick)
label(222,5,r"Odd ring length $n$ (logarithmic scale)")
label(24,168,r"\textbf{Scaled distance $ke$}","[l]")
dot(187,168,BLUE,4.5)
label(194,168,"Nearest wins","[l]")
dot(290,168,RED,6.5)
label(297,168,"Upper wins","[l]")
y0 = ypos(2*pi/3)
line(point(24,y0),point(420,y0),"zero",.7)
label(420,y0+8,r"$2\pi/3$","[r]")
for n in range(29,20000,2):
    k = n-2
    rounded,(low,high) = branches(n)
    # Strict selection checked using PI <= R*pi < PI+1.
    e_num = 8*R*(low+1)-4*R*(n+1)-k*PI
    if e_num <= 0 or (e_num-k)*k >= 64*R:
        continue
    if not (e_num>k and e_num*k<64*R and rounded==low):
        raise ArithmeticError("Ambiguous point")
    px,py = xpos(n),ypos(e_num*k/(8*R))
    if pick(n)[0] == high:
        dot(px,py,RED,6.5)
        label(px,py-8,r"{\scriptsize "+str(n)+"}")
    else:
        dot(px,py,BLUE,4.5)
save("rounding_plot", r"Odd lengths from 29 through 19,999 with $0<ke<8$, where "
     r"$e=\lfloor x_*\rfloor+1/2-x_*$. The labeled points are certified exceptions. "
     r"The line gives the limiting comparison boundary. At finite $n$ the certificate decides the winner.")
