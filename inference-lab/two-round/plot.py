# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'pdf.fonttype':42, 'font.size':9, 'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.edgecolor':'#a5b7c1','text.color':'#172d42','xtick.color':'#314555','ytick.color':'#314555'})
fig,axes=plt.subplots(1,2,figsize=(7.1,2.63),layout='constrained')
for ax,src,heading in zip(axes,['paired','native'],['A   NumPy  /  7 passes','B   C++  /  11 passes']):
    runs=json.load(open(src+'.json'))['runs']
    ax.set_title(heading,loc='left',color='#214c64',fontsize=10,fontweight='bold',pad=9)
    for j,(label,key,col) in enumerate([('All heads','full','#204e69'),('Guard','guarded','#008875')]):
        v=np.array([[p[key] for p in r['passes']] for r in runs.values()])
        x=np.arange(3)+(j-.5)*.31
        ax.bar(x,np.median(v,axis=1),width=.27,color=col,label=label,zorder=2)
        ax.scatter((x[:,None]+np.linspace(-.09,.09,v.shape[1])).ravel(),v.ravel(),s=7,c='#c86429',edgecolor='white',linewidth=.35,zorder=4)
    ax.set_xticks(range(3),['Seed '+s for s in runs])
    ax.set_ylabel('Microseconds per request')
    ax.set_ylim(0,ax.get_ylim()[1]*1.18)
    ax.yaxis.grid(color='#e4eaee')
    ax.legend(loc='upper right',frameon=False,ncol=2,handlelength=1.0,columnspacing=1.2,fontsize=8)
fig.savefig('paper/figure.pdf',metadata={'Author':'Edgar Uribe','Title':'Paired single-request CPU passes','CreationDate':None})
