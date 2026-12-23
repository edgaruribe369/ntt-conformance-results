# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Rebuild the vector figure from the example in the text."""
from fractions import Fraction as F
from minimax import synchronized, attempt_mass
m=24
q=[F(i+1,m) for i in range(m)]
r=synchronized(m,F(1,12))[1]
a,b=attempt_mass(q),attempt_mass(r)
print(r'\setlength{\unitlength}{1pt}\begin{picture}(385,139)')
for i in range(4):
    print(r'\put(30,%d){\color{pale}\line(1,0){342}}'%(24+31*i))
    print(r'\put(0,%d){\makebox(26,0)[r]{\footnotesize %d\%%}}'%(24+31*i,i*5))
for i in range(m):
    x=35+i*14
    for gap,shade,v in [(0,'ink',a[i]),(5,'copper',b[i])]:
        print(r'\put(%d,24){\color{%s}\rule{4.6pt}{%.4fpt}}'%(x+gap,shade,620*v))
    if i in (0,3,7,11,15,19,23):
        print(r'\put(%d,13){\makebox(10,0){\footnotesize %d}}'%(x,i+1))
print(r'\put(32,133){\small\color{ink}Equal gaps}\put(158,133){\small\color{copper}Minimum batch}')
print(r'\end{picture}')
