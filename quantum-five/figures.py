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


from math import cos, sin, pi, fsum


def dot(x,y,ink,size=4):
    draw.append(r"\put"+point(x,y)+r"{{\color{"+ink+r"}\circle*{"+str(size)+"}}}%")


def save(name,caption):
    draw.extend([r"\end{picture}",r"\caption{"+caption+"}",r"\label{fig:"+name+"}",r"\end{figure}"])
    Path("paper/"+name+".tex").write_text("\n".join(draw)+"\n", encoding="utf-8")


g = cos(pi/5)
s = sin(pi/5)
rows = [
    ("Physical decoder",sqrt((1+(3*g+4*s)/5)/5),BLUE),
    ("Outside vacuum fixed",sqrt((1+g+2*s*s/(5*g))/5),RED),
    ("Vacuum anchor",sqrt(.4),"zero"),
    ("Support only",sqrt((1+(g+sqrt(g*g+8*s*s/3))/2)/5),RED)]
draw = [header]
X = lambda h: 120+(h-.624)*16250
for h in (.624,.628,.632,.636,.640):
    line(point(X(h),30),point(X(h),36),"zero",.65)
    label(X(h),17,f"{h:.3f}")
label(120,165,r"\textbf{Mean recovered amplitude on five sites}","[l]")
line(point(X(sqrt(.4)),30),point(X(sqrt(.4)),146),"zero",.8)
line(point(X(.624),30),point(X(.640),30),'zero',.65)
for i,(name,h,ink) in enumerate(rows):
    y=134-i*31
    label(111,y,name,"[r]")
    line(point(120,y),point(X(h),y),ink,1.9)
    dot(X(h),y,ink,5.4)
    label(X(h)+8,y,r"\textcolor{"+ink+"}{"+f"{h:.6f}"+"}","[l]")
save("spectrum",r"The three $W_5$ calculations use the same anchor. Only the first optimizes physical decoding. The gray line uses the vacuum as anchor. The horizontal scale is truncated to compare the four values.")

draw = [header]
X = lambda n: 40+366*(n-200)/100
Y = lambda z: 29+12*(z-32)
for z in (32,34,36,38,40,42):
    grid(40,406,Y(z),str(z))
for n in range(200,301,20):
    label(X(n),14,str(n))
label(421,14,"$n$")
label(39,168,r"\textbf{Fourth-order coefficient}","[l]")
for x,color,txt in [(229,BLUE,"Prediction"),(326,RED,"Trial bound")]:
    dot(x,168,color,4)
    label(x+6,168,txt,"[l]")
for n in range(200,301):
    k = n-2
    w = pi*(n%2)
    m = round((n+k*w/4)/2)
    pred = 32+8*(2*m-n-k*w/4)**2
    signs = [1]*m+[-1]*(n-m)
    D = [2*(v+signs[(i+1)%n])/k for i,v in enumerate(signs)]
    d = [v+(w-fsum(D))/n for v in D]
    gain = fsum(-2*k*sin(v/2)**2+4*signs[i]*sin((v+d[i-1])/2)
                for i,v in enumerate(d))
    trial = n*n*(8-gain)
    line(point(X(n),Y(pred)),point(X(n),Y(trial)),"zero",.5)
    dot(X(n),Y(pred),BLUE,2.6)
    dot(X(n),Y(trial),RED,2.6)
save("residual",r"The fourth-order term $32+8r_n^2$ and the upper bound on $Z_n$ obtained by evaluating the signed two-run trial, for every length from 200 through 300. Even lengths form the lower band. The spread at odd lengths is deterministic. Neither series is a hardware measurement.")
