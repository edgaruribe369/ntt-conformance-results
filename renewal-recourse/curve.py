# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Generate curve.tex in the LaTeX paper folder using exact ordinate values."""
from fractions import Fraction as F
from recourse import optimum


def line(x,y,u,v):
    return (r'\qbezier[28]'+f'({x:.3f},{y:.3f})({(x+u)/2:.3f},{(y+v)/2:.3f})'
            f'({u:.3f},{v:.3f})')


def graph():
    def emit(s):
        print(s+'%')
    emit(r'\setlength{\unitlength}{1pt}\begin{picture}(366,168)(-28,-25)')
    for j in range(5):
        y = j*34
        emit(r'{\color{pale}\linethickness{0.45pt}\put(0,'+str(y)+r'){\line(1,0){320}}}')
        emit(r'\put(-4,'+str(y)+r'){\makebox(0,0)[r]{\scriptsize '+str(j*25)+r'\%}}')
        emit(r'\put('+str(j*80)+r',-9){\makebox(0,0){\scriptsize '+str(j*25)+r'\%}}')
    emit(r'\put(160,-22){\makebox(0,0){\small Slack as a fraction of window width}}')
    for color,fn in [('copper',lambda s:(1-s)**2/2),('ink',lambda s:1-optimum(s)[0])]:
        emit(r'{\color{'+color+r'}\linethickness{1.4pt}')
        last = None
        for j in range(101):
            s = F(j*j,10000)
            p = float(320*s),float(136*fn(s))
            if last is not None:
                emit(line(*last,*p))
            last = p
        emit('}')
    emit(r'\end{picture}')


if __name__ == '__main__':
    graph()
