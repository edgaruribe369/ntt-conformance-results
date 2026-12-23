# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Rebuild the two-panel figure in Section 14 from the archived checks."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
a=json.loads((here/'audit-results.json').read_text())['catalog']
g=json.loads((here/'game-results.json').read_text())
keys=list(a)
labels=['Certifi','Certifi +','Sigstore','Sigstore +']
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(7.3,2.8),sharey=True)
for ax,title,legend,x,y,limits,ticks in [
    (axes[0],'Mean bytes saved vs. grid',('Full catalog','Later objects'),
     [a[k]['vs_power_percent'] for k in keys],[a[k]['later_vs_power_percent'] for k in keys],
     (-5,3.3),[-4,-2,0,2]),
    (axes[1],'Peak expected overhead',('One unit','Capped mix'),
     [g[k]['peak_percent'] for k in keys],[g[k+'_cap']['mixed_percent'] for k in keys],
     (0,40),[0,10,20,30,40])]:
    ax.set_xlim(limits)
    ax.set_xticks(ticks,[str(v)+'%' for v in ticks])
    ax.set_title(title,loc='left',fontweight='bold',fontsize=10,pad=13,color='#16384a')
    ax.set_yticks(range(4),labels)
    ax.set_ylim(3.5,-.5)
    ax.tick_params(length=0,pad=6)
    ax.spines[:].set_visible(False)
    ax.grid(axis='x',color='#dee7ec',linewidth=.7)
    ax.set_axisbelow(True)
    ax.axvline(0,color='#8092a1',linewidth=.9)
    ax.hlines(range(4),x,y,color='#93a9b4',lw=2)
    ax.scatter(x,range(4),label=legend[0],color='#205573',s=39,zorder=5)
    ax.scatter(y,range(4),label=legend[1],color='#c55721',s=36,zorder=6,marker='D')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.18),ncol=2,frameon=False,
              borderaxespad=0,columnspacing=.9,handletextpad=.2,fontsize=8.7)
fig.subplots_adjust(left=.13,right=.96,bottom=.28,top=.81,wspace=.21)
fig.savefig(here/'paper/tradeoffs.pdf',metadata={'Author':'Edgar Uribe',
    'Title':'TLS framing results on two public collections','CreationDate':None})
