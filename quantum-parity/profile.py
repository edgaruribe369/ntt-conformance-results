"""Write the piecewise linear limiting profiles as LaTeX picture lines."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt

def dist(u):
    return abs(u-round(u))

def profile(t,delta):
    return -.375-dist(t/2)**2+2*dist(t/(2*sqrt(2))-delta)**2

def point(t,y):
    return f"({32+23*t:.4f},{90+110*y:.4f})"

print(r"""\begin{figure}[ht]
\centering\small
\definecolor{evenline}{rgb}{0,.33,.45}
\definecolor{oddline}{rgb}{.73,.21,.05}
\setlength{\unitlength}{1pt}
\begin{picture}(414,132)
\put(34,119){\color{evenline}\rule[2pt]{19pt}{1.3pt} Even lengths}
\put(160,119){\color{oddline}\rule[2pt]{19pt}{1.3pt} Odd lengths}
\put(330,119){$t=nx$}""")
for y,label in [(-.5,'-.50'),(-.25,'-.25'),(0,'0'),(.125,'.125')]:
    print(r'\put'+point(-.25,y)+r'{\makebox(0,0)[r]{$'+label+r'$}}')
    print(r'{\color[gray]{'+('0.35' if y==0 else '0.83')+r'}\Line'+point(0,y)+point(16,y)+'}')
for t in range(0,17,2):
    print(r'\put'+point(t,-.74)+r'{\makebox(0,0){$'+str(t)+r'$}}')
    print(r'{\color[gray]{.87}\Line'+point(t,-.63)+point(t,.125)+'}')
for delta,col in [(.5,'evenline'),(0,'oddline')]:
    # Quadratic coefficients cancel. Corners occur at half-integer phases.
    breaks={0.,16.,*range(1,16,2)}
    breaks.update(k*sqrt(2) for k in range(0 if delta else 1,12,2))
    breaks=sorted(breaks)
    print(r'{\linethickness{1.2pt}\color{'+col+'}')
    for a,b in zip(breaks,breaks[1:]):
        assert abs(profile((a+b)/2,delta)-(profile(a,delta)+profile(b,delta))/2)<1e-12
        print(r'\Line'+point(a,profile(a,delta))+point(b,profile(b,delta)))
    print('}')
print(r"""\end{picture}
\caption{The two limiting profiles $F_n(t)$. Above zero the perpendicular geometry is closer to constant. Positive peaks recur as the two phases realign. The lines describe the scaling limit.}
\end{figure}""")
