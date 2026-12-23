# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Rebuild the analytical figure. No empirical data are required."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
mpl.rcParams.update({'font.size':9.1,'axes.titlesize':10,'axes.titleweight':'bold',
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#889baa',
 'font.family':'DejaVu Sans','text.color':'#193956','xtick.color':'#193956',
 'ytick.color':'#193956','pdf.fonttype':42,'axes.labelcolor':'#193956'})
fig,(a,b)=plt.subplots(1,2,figsize=(6.65,2.96),layout="constrained")
x=np.linspace(0,1,301)
p,q=np.meshgrid(x,x)
gain=lambda p,q:p*q*(1-p)*(1-q)*(4-p-q+.75*p*q)
g=gain(p,q)
val=3*g/(10-9*p*q)*100
im=a.imshow(val,origin='lower',extent=(0,1,0,1),aspect='auto',cmap='GnBu',vmin=0,vmax=9)
a.set_xlabel('Low probability p')
a.set_ylabel('Low probability q')
a.set_title('A   Fewer evaluations (%)',loc='left')
cs=a.contour(p,q,val,levels=[1,3,5,7],colors=['#305068','#305068','#ffffff','#ffffff'],linewidths=.85)
a.clabel(cs,inline=True,fmt='%d',fontsize=8)
a.plot([0,1],[0,1],lw=1,ls=':',c='#f9af49')
b.set_title('B   Equal rates',loc='left')
b.set_xlabel('Low probability p = q')
b.set_ylabel('Mean evaluations per request')
b.set_axisbelow(True)
b.grid(axis='y',color='#dce6eb',lw=.65)
b.plot(x,10-9*x*x,'--',color='#c65117',lw=1.7,label='Separate')
b.plot(x,10-9*x*x-3*gain(x,x),color='#10647d',lw=1.8,label='Joint')
b.set_xlim(0,1)
b.set_ylim(.6,10.4)
b.legend(loc='lower left',frameon=False,fontsize=8)
for ax in [a,b]: ax.set_xticks([0,.25,.5,.75,1.])
fig.savefig(Path(__file__).resolve().parent/'paper'/'gain.pdf',metadata={'Author':'Edgar Uribe','CreationDate':None})
