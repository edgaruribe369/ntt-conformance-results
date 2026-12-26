# SPDX-License-Identifier: MIT
from policy import solve,retained,evaluate
from paths import paths,scenarios,initial,ceil
from itertools import groupby
from csv import writer
import sys

def policies():
    for m,group in groupby(paths(),key=lambda z:z[0]):
        rows=list(group)
        base=rows[0][4]
        for label in ['all','local','templates','direct65']:
            ds={r[6] for r in rows if label=='all' or (label=='local' and r[1]=='local')
                or (label=='templates' and r[1]!='local')
                or (label=='direct65' and r[2]=='ML-DSA-65' and r[3]==0)}
            for L in [1200,2400,4800]:
                acts=retained(base,ds,L)
                out=[]
                for k in (1,2,3,None):
                    v,p=solve(base,ds,L,k)
                    assert evaluate(base,ds,L,p)==v
                    out.append(str(v))
                yield m,label,L,len(acts),*out

def layout(sh,hand,m,h,coalesce):
    u=initial(sh+5,m)
    if not coalesce:
        return u+hand+h*ceil(hand,m-h)
    first=ceil(sh+5,m-49)
    prefix=(first-1)*m
    last=sh+5+49*first-prefix
    if m-last<=h:
        return u+hand+h*ceil(hand,m-h)
    chunk=min(m-last-h,hand)
    left=hand-chunk
    return prefix+max(1200,last+h+chunk)+left+h*ceil(left,m-h)

def sensitivity():
    historical=[p for p in scenarios() if p[0]!='local']
    for h in (48,50):
        for coalesce in (False,True):
            for m in range(1200,1473):
                for (alg,inter),ls in groupby(historical,key=lambda t:t[1:3]):
                    pairs=[]
                    for label,_,_,ch,sh,hand in ls:
                        server=layout(sh,hand,m,h,coalesce)
                        need=initial(ch,m,ceil(server,3)) if server<=10*m else 0
                        pairs.append((hand,server,need,label))
                    if all(z[2] for z in pairs):
                        first,last=min(pairs),max(pairs)
                        yield h,int(coalesce),m,alg,inter,last[0]-first[0],last[1]-first[1],last[2]-first[2]

if __name__=='__main__':
    for name,header,rows in [
        ('games','M family price actions pure two three unrestricted',policies()),
        ('layout','hs_overhead coalesce M algorithm intermediate crypto_span server_span need_span',sensitivity())]:
        with open(name+'.csv','w',newline='') as f:
            w=writer(f,lineterminator='\n')
            w.writerow(header.split())
            w.writerows(rows)
