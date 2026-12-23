# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Plot paired timing ratios from the archived run, using a log axis."""
import json
from math import log2
from pathlib import Path
from statistics import median

batches=json.loads(Path(__file__).with_name('field_times.json').read_text())['batches']
names=[('baseline','Original'),('clavis3','Clavis3'),('clavisxgr','ClavisXGR'),
       ('toshiba_production','Toshiba LE'),('COW','Rail COW'),('T12','Rail T12'),
       ('Cambridge','Cambridge')]


def xpos(value):
    return 136+104*log2(value)


def put(x,y,t):
    print(r'\put(%.2f,%.2f){%s}'%(x,y,t))


print(r'\begin{picture}(432,173)\footnotesize')
for tick in [0.75,1,1.5,2,3,4,6]:
    color='copper' if tick==1 else 'pale'
    put(xpos(tick),19,r'\color{%s}\line(0,1){151}'%color)
    put(xpos(tick),8,r'\makebox(0,0){%g}'%tick)
for row,(key,label) in enumerate(names):
    y=158-21*row
    put(78,y,r'\makebox(0,0)[r]{%s}'%label)
    a=batches[key]['samples_ms']
    ratios=[f[0]/w[0] for f,w in zip(a['choose_fused'],a['choose_adaptive'])]
    for i,ratio in enumerate(ratios):
        put(xpos(ratio),y+(i%5-2)*2.2,r'\color{ink}\circle*{2.8}')
    put(xpos(median(ratios))-0.8,y-6.4,r'\color{copper}\rule{1.6pt}{12.8pt}')
print(r'\end{picture}')
