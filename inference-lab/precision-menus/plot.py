# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Rebuild the frontier plot from reported, rational piecewise linear costs."""
import json
from fractions import Fraction as F
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
mpl.rcParams.update({'pdf.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#a3b6c4','axes.labelcolor':'#243b4f','xtick.color':'#243b4f','ytick.color':'#243b4f'})
records=json.load(open('frontier.json'))['records']
fig,ax=plt.subplots(figsize=(6.65,2.85),layout='constrained')
for methods,s,label,col,ls in [
    ('UCL',0,'bf16, exact','#103f5b','-'),('UCL',1,'bf16, +1','#007861','-'),
    ('UCL',2,'bf16, +2','#66899d','--'),('UCLF',0,'With fp16, exact','#b85017','-'),
    ('UCLF',1,'With fp16, +1','#60378b','--')]:
    seg=next(d['segments'] for d in records if d['methods']==methods and d['extra_passages']==s)
    pts=[(F(b[k]),F(b['mean_intercept'])+F(b['mean_slope'])*F(b[k])) for b in seg for k in ('from','to')]
    x,y=zip(*sorted(set(pts)))
    ax.plot(list(map(float,x)),list(map(float,y)),color=col,ls=ls,marker='o',markersize=4,
            linewidth=1.9,markeredgewidth=.5,markeredgecolor='white',label=label)
ax.set_xticks([0,1/4,1/3,1/2,2/3,3/4,1],['0','1/4','1/3','1/2','2/3','3/4','1'])
ax.set_yticks([1,1.5,2,2.5,3])
ax.set(xlim=(-.015,1.015),ylim=(.91,3.12),ylabel='Mean variants loaded',xlabel='Allowed total variation radius')
ax.grid(color='#e9eff1',lw=.8)
ax.legend(frameon=False,loc='center left',bbox_to_anchor=(1,.5),labelspacing=1)
fig.savefig('paper/menus.pdf',metadata={'Author':'Edgar Uribe','Title':'Privacy and mean menu cost','CreationDate':None})
