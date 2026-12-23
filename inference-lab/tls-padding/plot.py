# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Rebuild the two charts. Run after the wire experiments or use archived results."""
from pathlib import Path
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
ROOT=Path(__file__).resolve().parent
mpl.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
  'axes.spines.bottom':False,'font.size':9,'axes.titlesize':10,'axes.titleweight':'bold',
  'axes.titlecolor':'#18374c','axes.labelcolor':'#294359','xtick.color':'#354d60',
  'ytick.color':'#354d60','xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42})
meta={'Author':'Edgar Uribe','CreationDate':None,'ModDate':None}
def guides(ax):
    ax.grid(axis='y',color='#dde6ec',lw=.72)
    ax.set_axisbelow(True)
def finish(f,title):
    f.tight_layout(w_pad=1.5)
    f.savefig(ROOT/'paper'/(title+'.pdf'),bbox_inches='tight',pad_inches=.05,metadata=meta)
    plt.close(f)
f,(a,b)=plt.subplots(1,2,figsize=(6.35,2.39))
g=np.arange(2,257)
q=1-1/g**.5
p=q**g
v=g*(1-q)*q**(g-1)
y=.8/4*((1-1/g)**g+3*p*p+2*p*v)
a.set_title('A   Shared multiplier of 0.8',loc='left')
a.set_xscale('log',base=2)
a.axhline(.2/np.e,ls=':',color='#768893',lw=1.35)
a.plot(g,y,color='#0b7371',lw=2,label='Scaled')
a.plot(g,.8*p,color='#be542d',lw=2,ls='--',label='Product')
a.set_xticks([2,8,32,128,256],['2','8','32','128','256'])
a.set_ylim(0,.104)
a.set_xlabel('Groups')
a.set_ylabel('Short fraction')
a.yaxis.set_major_formatter(PercentFormatter(1,0))
a.legend(frameon=False,loc='lower right',fontsize=8)
b.set_title('B   Worst-case separation',loc='left')
x=np.linspace(0,.1,501)
for n,c,style in [(8,'#163e5d','-.'),(2,'#0b7371','-'),(1,'#be542d','--')]:
    b.plot(x,1-(1-x)**(2*n),color=c,lw=1.8,ls=style,label='n = '+str(n))
b.set_xlabel('Rate tolerance')
b.set_ylabel('TV diameter')
b.xaxis.set_major_formatter(PercentFormatter(1,0))
b.yaxis.set_major_formatter(PercentFormatter(1,0))
b.legend(frameon=False,fontsize=8)
for ax in (a,b):guides(ax)
finish(f,'limits')
if (ROOT/'heterogeneous-results.json').stat().st_size:
    rows=json.loads((ROOT/'heterogeneous-results.json').read_text())['results']['ten']
    keys=['plain_size','full','balanced','scaled','product','fixed']
    names=['Unpadded','Full','Balanced','Scaled','Product','Fixed']
    colors=['#8699a8','#be542d','#df9250','#087c74','#173f5e','#5d7383']
    f,(a,b)=plt.subplots(1,2,figsize=(6.35,2.38),gridspec_kw={'width_ratios':[1.2,1]})
    for ax,field,title in [(a,'mean_record_bytes','A   Observed bytes per record'),(b,'tv_diameter','B   Modeled TV diameter')]:
        xs=[rows[k][field] for k in keys]
        ax.barh(np.arange(len(keys)),xs,color=colors,height=.70)
        ax.set_title(title,loc='left')
        ax.set_yticks(range(6),names if ax==a else ['']*6)
        ax.invert_yaxis()
        ax.set_xticks([])
        ax.set_xlim(0,max(xs)*1.33)
        for i,x0 in enumerate(xs):
            ax.text(x0+max(xs)*.018,i,(f'{x0:,.1f}' if ax==a else f'{x0:.4f}'),va='center',fontsize=8)
    finish(f,'costs')
