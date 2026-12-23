# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Generate the figures from exact formulas and archived runs."""
import json
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import numpy as np
from scipy.stats import binom
from window import means
HERE=Path(__file__).resolve().parent
mpl.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.titleweight':'bold',
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#889baa',
 'font.family':'DejaVu Sans','text.color':'#193956','xtick.color':'#193956',
 'ytick.color':'#193956','pdf.fonttype':42,'axes.labelcolor':'#193956'})
def save(fig,name):
    fig.savefig(HERE/'paper'/name,metadata={'Author':'Edgar Uribe','CreationDate':None})
def base(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dce6eb',lw=.65)
def phase():
    fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.9),layout='constrained')
    for ax in (a,b):base(ax)
    a.set_title('A   Short fraction at p = 0.5',loc='left')
    b.set_title('B   At G = 2ⁿ',loc='left')
    for n,c in [(8,'#bd561d'),(16,'#257793'),(32,'#163347')]:
        v=means(n)
        g=np.unique(np.round(2**np.linspace(1,n*1.4,200)))
        tail=np.exp(g[:,None]*np.log1p(-binom.cdf(np.arange(n),n,.5)))
        a.plot(np.log2(g)/n,tail@np.diff(v)/n,color=c,lw=1.6,label=f'n = {n}')
    a.set_xlim(0,1.35)
    a.set_xlabel('log₂(G) / n')
    a.set_ylabel('Expected K / n')
    a.axvline(1,ls=':',color='#899aa4')
    a.legend(frameon=False,fontsize=8)
    data=json.loads((HERE/'window-results.json').read_text())
    v=[x for x in data['examples'] if 2**x['n']==x['groups']]
    b.plot([x['n'] for x in v],[x['thinning'] for x in v],'-o',lw=1.6,
           markeredgecolor='white',color='#156b7c',label='Posterior thinning')
    b.axhline(data['critical_limit'],lw=1.4,color='#bd561d',ls='--',label='Limit')
    b.set_xscale('log',base=2)
    ticks=[x['n'] for x in v]
    b.set_xticks(ticks,list(map(str,ticks)))
    b.set_ylabel('Expected K per block')
    b.set_xlabel('Batch size n')
    b.legend(frameon=False,fontsize=8)
    save(fig,'scaling.pdf')
def replay():
    data=json.loads((HERE/'live-results.json').read_text())['totals']
    fig,axes=plt.subplots(1,2,figsize=(6.65,2.65),layout='constrained',sharey=True)
    for n,ax in enumerate(axes,2):
        base(ax)
        ax.set_title(('A   Two requests' if n==2 else 'B   Three requests'),loc='left')
        for j,(k,c) in enumerate([('prefix','#879db1'),('product','#bf5826'),('balanced','#247b8f'),('joint','#16364f')]):
            vals=[data[f'n{n}-{t}']['observed'][k+'_heads']/18000 for t in (1,2,4,8)]
            ax.bar(np.arange(4)+(j-1.5)*.205,vals,width=.187,color=c)
        ax.set_xticks(range(4),['1','2','4*','8*'])
        ax.set_xlabel('Temperature')
        ax.set_ylim(0,10.7)
    axes[0].set_ylabel('Evaluations per request')
    fig.legend(axes[0].containers,['Prefix','Product','Balanced','Full'],ncol=4,loc='outside upper center',frameon=False)
    save(fig,'replay.pdf')
if __name__=='__main__':phase();replay()
