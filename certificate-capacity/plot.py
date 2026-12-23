# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Vector plot of minimum per-minute issuance by hour of scenario identification."""
import json
from pathlib import Path
d=json.loads(Path(__file__).with_name('results.json').read_text())
X=lambda k:44+3.04*k
Y=lambda a:30+(a-2100)*.185
def label(x,y,s,align='c'):
    print(r'\put(%.2f,%.2f){\makebox(0,0)[%s]{%s}}'%(x,y,align,s))
print(r'\begin{picture}(435,183)\footnotesize')
for a in [2200,2400,2600,2800]:
    label(38,Y(a),format(a,','),'r')
    print(r'\put(44,%.2f){\color{pale}\line(1,0){365}}'%Y(a))
for k in range(0,121,12):
    label(X(k),18,str(k))
label(217,2,'Hours elapsed before the affected group is known')
label(44,174,'Minimum sustained certificates per minute','l')
points=[(X(k),Y(a)) for k,a in enumerate(d['minimum_by_notice_hour'])]
print(r'{\color{ink}\linethickness{1.4pt}')
for (x,y),(u,v) in zip(points,points[1:]):
    print(r'\qbezier(%.2f,%.2f)(%.2f,%.2f)(%.2f,%.2f)'%(x,y,(u+x)/2,(y+v)/2,u,v))
print(r'}')
print(r'\put(%.2f,%.2f){\color{copper}\circle*{5}}'%points[64])
label(X(64)-10,Y(2383)+5,'hour 64','r')
print(r'\end{picture}')
