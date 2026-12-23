# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Write a vector figure to stdout for use with pdfLaTeX."""
from pathlib import Path
import json
rows=json.loads((Path(__file__).parent/'results.json').read_text())['der']['frontier']
def X(i):
    return 32+5.94*(i-2)
def Y(y):
    return 30+0.125*y
def label(x,y,word,align='c'):
    print(r'\put(%.2f,%.2f){\makebox(0,0)[%s]{%s}}'%(x,y,align,word))
print(r'\begin{picture}(430,188)\footnotesize')
for value in [0,300,600,900,1122]:
    print(r'\put(32,%.2f){\color{pale}\line(1,0){363}}'%Y(value))
    label(27,Y(value),f'{value:,}','r')
for i in [2,10,20,30,40,50,60]:
    label(X(i),19,str(i))
label(210,4,'Retained snapshots including endpoints')
label(32,182,'Pair transitions retained','l')
for col,color in [(3,'copper'),(2,'ink')]:
    points=[(X(i),Y(row[col])) for row in rows for i in [row[0]] if i<=63 and row[col] is not None]
    print(r'{\color{%s}\linethickness{1.4pt}'%color)
    for (x,y),(u,v) in zip(points,points[1:]):
        print(r'\qbezier(%.2f,%.2f)(%.2f,%.2f)(%.2f,%.2f)'%(x,y,(u+x)/2,(y+v)/2,u,v))
    print('}')
for n,y,labeltext in [(33,684,'Quarterly'),(10,394,'394'),(59,1122,'1,122')]:
    print(r'\put(%.2f,%.2f){\circle*{4}}'%(X(n),Y(y)))
    label(X(n)+6,Y(y)-6,labeltext,'l')
print(r'\end{picture}')
