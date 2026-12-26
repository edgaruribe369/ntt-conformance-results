"""Generate the vector figure included in the paper."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from rates import density,critical,sqrt

print(r"""\begin{figure}[ht]
\centering\small
\definecolor{ink}{rgb}{.03,.30,.44}
\setlength{\unitlength}{1pt}
\begin{picture}(404,148)""")
for i in range(6):
    y=20+23*i
    print(rf"\put(27,{y}){{\makebox(0,0)[r]{{{i/5:.1f}}}}}")
    print(rf"{{\color[gray]{{.82}}\Line(32,{y})(382,{y})}}%")
for i in range(6):
    x=32+70*i
    print(rf"\put({x},9){{\makebox(0,0){{{i/2:.1f}}}}}")
print(r"\put(393,9){\makebox(0,0){$u$}}")
last=None
for j in range(251):
    u=j/100
    rho=density(sqrt(u),1024) if u<critical**2 else 0
    point=f"({32+140*u:.3f},{20+115*rho:.3f})"
    if last: print(r"{\color{ink}\linethickness{1.25pt}\Line"+last+point+"}%")
    last=point
x=32+140*critical**2
print(rf"{{\color[gray]{{.4}}\Line({x:.3f},20)({x:.3f},128)}}")
print(rf"\put({x-4:.3f},129){{\makebox(0,0)[r]{{$u_*\approx2.194$}}}}")
print(r"""\end{picture}
\caption{Computed phase area $\rho(\sqrt u)$ against $u=nx^2$. The height is a fraction of adjacent comparisons in the scaling limit. Its integral gives the leading count coefficient. The vertical line marks the theoretical cutoff.}
\end{figure}""")
