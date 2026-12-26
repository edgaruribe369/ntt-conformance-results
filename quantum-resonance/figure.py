"""Generate the period-two profiles as an editable vector figure."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from profile import Phase
import math

print(r"""\begin{figure}[htb]
\centering\small
\definecolor{ocean}{rgb}{.01,.29,.45}
\definecolor{rust}{rgb}{.79,.28,.05}
\definecolor{pine}{rgb}{.04,.42,.29}
\setlength{\unitlength}{1pt}
\begin{picture}(410,168)""")
for i in range(-5,1):
    y = 145+i*23
    print(rf"\put(34,{y}){{\makebox(0,0)[r]{{${i/100:.2f}$}}}}%")
    print(rf"{{\color[gray]{{{.55 if i==0 else .86}}}\Line(39,{y})(394,{y})}}%")
for i in range(5):
    print(rf"\put({39+i*88.75},10){{\makebox(0,0){{${i/2:g}$}}}}%")
for idx,(u,ink) in enumerate([(0,"ocean"),(1,"rust"),(4,"pine")]):
    x = 78+idx*115
    print(rf"{{\color{{{ink}}}\linethickness{{1.5pt}}\Line({x},160)({x+18},160)}}%")
    print(rf"\put({x+24},160){{\makebox(0,0)[l]{{$u={u}$}}}}%")
    d = 1/math.sqrt(5)
    cell = Phase(.8/(4*d),u/(10*d))
    prev = None
    for j in range(241):
        t = j/120
        point = f"({39+t*177.5:.2f},{145+2300*d*d*cell(t):.3f})"
        if prev:
            print(r"{\color{"+ink+r"}\linethickness{1.25pt}\Line"+prev+point+"}%")
        prev = point
print(r"""\end{picture}
\caption{Theoretical arithmetic correction $d^2T_\eta$ against phase after the parity shift, at $c=1$ and ratio $3+u/\sqrt n$. The smooth coefficient has been subtracted. Detuning damps the oscillation and changes its mean. Curves use the limiting formula, without a fit to finite samples.}
\label{fig:phase}
\end{figure}""")
