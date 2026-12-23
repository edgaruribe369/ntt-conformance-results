# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Render the two benchmark panels from saved analytic curves."""
import json
from pathlib import Path
from fractions import Fraction
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
mpl.rcParams.update({'pdf.fonttype':42, 'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#95acb9','xtick.color':'#314555','ytick.color':'#314555'})
home=Path(__file__).resolve().parent
rows=json.loads((home/'costs-results.json').read_text())
fig,axes=plt.subplots(1,2,figsize=(6.65,2.68),layout='constrained')
for t,ax in enumerate(axes,1):
    v=rows[str(t)+'-pooled']
    line=v['sampled_means']
    ax.set_title(f'{"AB"[t-1]}    Temperature {t}',loc='left',fontsize=10,color='#19435e',pad=10,fontweight='bold')
    x=list(range(len(line)))
    ax.plot(x,list(line.values()),'-o',color='#176684',lw=2,markersize=5,markeredgecolor='white',markeredgewidth=.7,label='Unknown laws')
    ob=float(Fraction(v['oracle']))
    ax.axhline(ob,lw=1.5,ls='--',color='#c6622c',label='Known laws')
    ax.set_ylim(ob-.17*(max(line.values())-ob),max(line.values())*1.008)
    ax.set_xticks(x,list(line.keys()),fontsize=7.8)
    ax.set_xlabel('Observations per group',color='#314555')
    ax.yaxis.grid(color='#e3ebee')
    ax.legend(frameon=False,fontsize=8)
axes[0].set_ylabel('Mean conditional evaluations')
fig.savefig(home/'paper'/'ranks.pdf',metadata={'Author':'Edgar Uribe','Title':'Sample-size cost on two pooled empirical distributions','CreationDate':None})
