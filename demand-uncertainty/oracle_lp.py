# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent oracle using replenishment boundaries and cumulative LP."""
from math import ceil
from datetime import datetime
from bisect import bisect_left
from itertools import accumulate
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import sys
from cambridge import _checked
if not __debug__: raise RuntimeError('requires assertions enabled')
DATA=Path(__file__).parent
def raw():
 rows=[line.split('\t') for line in _checked(Path(sys.argv[1]),'3b_1.txt',False).decode('ascii').splitlines()[1:]]
 t0=datetime.fromisoformat(rows[23][0])
 assert rows[23][1]=='1000'
 times=[int((datetime.fromisoformat(t)-t0).total_seconds()) for t,n in rows[23:]]
 levels=[int(n) for t,n in rows[23:]]
 inflows=[0]; served=[0]
 for prev,new in zip(levels,levels[1:]):
  inc=(new>prev)*200
  inflows.append(inflows[-1]+inc)
  served.append(served[-1]+prev+inc-new)
 return times,inflows,served

def grid(t,w):
 return sorted(set([bisect_left(t,i) for i in range(0,t[-1],w)]+[len(t)-1]))

def compressed(t,w,sites):
 eidx=[k for k in range(1,len(t)) if w[k]>w[k-1]]
 starts=[0]+eidx
 ends=[k-1 for k in eidx]+[len(t)-1]
 points=sorted(set(starts+ends+sites))
 ix={k:i for i,k in enumerate(points)}
 pairs=[(i,j) for i in starts for j in ends if i<j]
 return ix,pairs

def min_lp(points,pairs,s,d,c,edges,error=0):
 # Require deficit on every candidate interval <=r. Preserve all endpoint bounds.
 nodes=sorted(points)
 L=len(points)
 rows=[];cols=[];vals=[];b=[]
 def row(parts,hi):
  for col,v in parts: rows.append(len(b));cols.append(col);vals.append(v)
  b.append(hi)
 for a,j in zip(nodes,nodes[1:]):
  row([(points[j],1),(points[a],-1)],c[j]-c[a])
  row([(points[j],-1),(points[a],1)],0)
 for a,j in pairs:
  row([(points[j],1),(points[a],-1),(L,-1)],s[j]-s[a])
 bounds=[(0,None)]*(L+1)
 for i in edges:
  e=0 if i in (0,len(d)-1) else error
  bounds[points[i]]=(max(0,d[i]-e),min(d[-1],d[i]+e))
 A=coo_matrix((vals,(rows,cols)),shape=(len(b),L+1)).tocsr()
 sol=linprog([0]*L+[1],A_ub=A,b_ub=b,bounds=bounds,method='highs')
 assert sol.success
 return ceil(sol.fun-1e-8)

def calculate(data,sec,fixed,native=False):
 t,s,d=data
 ix=grid(t,sec)
 t,s,d=([x[i] for i in ix] for x in [t,s,d])
 N=len(t)-1
 edges=grid(t,3840) if fixed else list(range(0,N,64 if not native else native))+[N]
 assert len(set(edges))==len(edges)
 if fixed:assert [ix[k] for k in edges]==grid(data[0],3840)
 site=[0]*len(t);m=[0.]*len(t)
 peaks=[];bads=[];peakmult=0
 for k,(a,b) in enumerate(zip(edges,edges[1:])):
  duration=t[b]-t[a]; volume=d[b]-d[a]
  bad=0
  for j in range(a+1,b+1):
   amount=(t[j]-t[j-1])*volume
   count=(d[j]-d[j-1])*duration
   bad+=int(10*count>11*amount)
   peaks.append(11*amount//(10*duration))
   if amount:peakmult=max(peakmult,count/amount)
   m[j]=d[a]+volume*(t[j]-t[a])/duration
   site[j]=k
  bads.append(bad)
 points,pairs=compressed(t,s,edges)
 def mx(c,absolute=True):
  # Entire middle blocks have known contributions. Independent endpoint choices.
  high=0
  for i,j in pairs:
   turn=edges[site[i]+1]
   start=edges[site[j]]
   if site[i]==site[j]:
    bound=min(d[turn]-d[edges[site[i]]],c[j]-c[i])
   else:
    bound=min(d[turn]-d[edges[site[i]]],c[turn]-c[i])+(d[start]-d[turn])+min(d[edges[site[j]+1]]-d[start],c[j]-c[start])
   high=max(high,bound-s[j]+s[i])
  return high
 flat=max(m[j]-m[i]-s[j]+s[i] for i,j in pairs)
 fluid=mx([v*1.1 for v in m])
 real=max(d[j]-d[i]-s[j]+s[i] for i,j in pairs)
 result=dict(slots=N,blocks=len(edges)-1,invalid_blocks=sum(x>0 for x in bads),
                invalid_slots=sum(bads),peak_multiple=round(peakmult,8),served_replay=real,
                flat=round(flat,8),upper_fluid=round(fluid,8),
                upper_over_flat=round(fluid/flat,8),replay_over_flat=round(real/flat,8),
                integer_if_admitted=None)
 if sum(bads)==0:
  c=list(accumulate(peaks,initial=0))
  result['integer_if_admitted']=[min_lp(points,pairs,s,d,c,edges),mx(c)]
 if native:
  c=list(range(len(t)))
  result['minimum_raw']=[min_lp(points,pairs,s,d,c,edges,e) for e in (0,1,5)]
  result['max_raw']=mx(c)
  result['unbounded']=mx([v*100000 for v in c])
 return result

if __name__=='__main__':
 data=raw()
 ref=json.loads((DATA/'resolution.json').read_text())
 for name,arr in ref.items():
  for r in arr:
   answer=calculate(data,r['seconds'],name.startswith('fixed'))
   for k,v in answer.items():
    if isinstance(v,float):assert abs(v-r[k]) <1e-6,(name,r['seconds'],k,v,r[k])
    else:assert v==r[k],(name,r['seconds'],k,v,r[k])
   print(name,r['seconds'],'PASS',flush=True)
 for r in json.loads((DATA/'study.json').read_text())['cambridge']:
  a=calculate(data,1,False,r['width'])
  assert (a['minimum_raw']==[i[1] for i in r['meter_error_min_max']] and
    a['max_raw']==r['meter_error_min_max'][0][2] and a['unbounded']==r['fluid_no_peak'] and
    a['upper_fluid']==r['fluid_peak'] and a['flat']==r['fluid_flat'] and a['invalid_blocks']==r['violating_blocks'])
  print('native',r['width'],'PASS',flush=True)
