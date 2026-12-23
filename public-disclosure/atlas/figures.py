# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Generate the three vector figures next to their manuscripts."""
from pathlib import Path
from math import log
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from fractions import Fraction

ink,green,orange="#172F41","#007568","#B74E2B"
plt.rcParams.update({"font.size":10,"text.color":ink,"axes.labelcolor":ink,
                    "axes.edgecolor":"#AABDBD","axes.spines.right":False,
                    "axes.spines.top":False,"xtick.color":ink,"ytick.color":ink,
                    "pdf.fonttype":42})
root=Path(__file__).resolve().parent
def save(where):
    plt.savefig(root.parent/where/"figure.pdf",bbox_inches="tight",pad_inches=.035,
                metadata={"Author":"Edgar Uribe","CreationDate":None})
    plt.close()
def grid(ax):
    ax.grid(axis="y",linewidth=.5,color="#D2DDDD")
    ax.set_axisbelow(True)

def kl(u,p):
    return u*np.log2(u/p)+(1-u)*np.log2((1-u)/(1-p))

fig,ax=plt.subplots(figsize=(6.6,3))
p,q=1/8,2/11
u=np.linspace(p,q,401)
ax.plot(1000*kl(u,p),1000*kl(u,q),color=green,lw=2.3)
m=log((1-p)/(1-q))/log(q*(1-p)/(p*(1-q)))
for v,title,off in [(p,"First release optimal",(9,0)),(q,"Joint view optimal",(-94,14)),(m,"Equal penalties",(17,13))]:
    a,b=1000*kl(v,p),1000*kl(v,q)
    ax.scatter(a,b,s=35,color=orange,zorder=5)
    ax.annotate(title,xy=(a,b),xytext=off,textcoords="offset points")
ax.plot([0,1000*kl(m,p)],[0,1000*kl(m,p)],"--",lw=1,color=ink)
ax.set(xlabel="First-release excess information (millibits)",ylabel="Joint excess (millibits)",xlim=(-.6,20),ylim=(-1,19))
grid(ax);save("first")

fig,axes=plt.subplots(2,1,figsize=(6.7,3.25),sharex=True)
for ax,b in zip(axes,[7,8]):
    n=1<<b
    ax.plot([0,b/(b+1)],[n,n],color=green,lw=2)
    for t in range((b+2)//2,b+1):
        v=b/(2*t)
        if v>b/(b+1):
            continue
        k=n//8 if (b,t)==(7,4) else n//2
        ax.plot([v,v],[k,n],":",color="#99A9A5")
        ax.scatter(v,k,s=30,color=orange,zorder=4)
        ax.scatter(v,n,s=27,color="white",edgecolor=green,zorder=4)
    ax.text(.018,n*.53,f"{b} bits",color=ink)
    ax.set(ylim=(0,n*1.18),yticks=([16,64,128] if b==7 else [0,128,256]),xlim=(0,.93))
    grid(ax)
axes[-1].set_xlabel("Allowed mean distance, e")
fig.supylabel("Minimum layouts",x=-.02,fontsize=10)
save("second")

fig,ax=plt.subplots(figsize=(6.7,2.85))
vals=json.loads((root/"simulator-results.json").read_bytes())["cases"]["hamming743"]["by_epsilon"]
knots=[(0,7),(1/16,15/4),(1/2,3/2),(15/16,0),(1,0)]
ax.plot(*zip(*knots),lw=2.2,color=green)
ax.scatter([float(Fraction(v)) for v in vals],[float(Fraction(x["cost"])) for x in vals.values()],color=orange,s=22,zorder=5)
ax.annotate("1/16 tolerance, 3.75 units",xy=(1/16,3.75),xytext=(.21,5.5),arrowprops={"arrowstyle":"-","color":ink})
ax.set(xlim=(-.02,1.02),ylim=(-.25,7.4),xlabel="Worst-case simulation error (total variation)",ylabel="Expected extra units")
grid(ax)
save("third")
