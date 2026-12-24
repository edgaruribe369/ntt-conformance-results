# SPDX-License-Identifier: MIT
import csv,statistics as stats
from fractions import Fraction
from pathlib import Path
import sys
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../tree-views')
D={(int(p),int(u),int(v)):int(f) for p,u,v,h,a,f in list(csv.reader(open(root/'sizes.csv')))[1:]}
r=list(csv.DictReader(open('replay.csv')))
assert len(r)==2576
print("payload,kem,roots,positive_increment,median_pair%,median_cap3%,median_increment_pp,max_increment_pp")
for p in [512,4096,16384,63000]:
 for k in [768,1024]:
  a=[x for x in r if int(x['payload'])==p and int(x['kem'])==k]
  assert len(a)==322
  F=[D[p,j,0] if k==768 else D[p,0,j] for j in (1,2,3)]
  alpha=Fraction(3*F[0]-F[2],2*F[0]-F[1])
  assert all(int(x['savings3'])<=alpha*int(x['pair']) for x in a)
  m=[100*int(x['pair'])/int(x['solo']) for x in a]
  t=[100*int(x['savings3'])/int(x['solo']) for x in a]
  d=[v-u for u,v in zip(m,t)]
  print(p,k,len(a),sum(x>0 for x in d),*(f"{x:.4f}" for x in [stats.median(m),stats.median(t),stats.median(d),max(d)]),sep=",")
print("largest peak",max(int(x['peak']) for x in r),"largest operations",max(int(x['operations']) for x in r))
z=[(100*(int(x['savings3'])-int(x['pair']))/int(x['solo']),x) for x in r]
best=max(z,key=lambda x:x[0]);print("max improvement example",best)
print("cap-three strictly improves",sum(int(x['savings3'])>int(x['pair']) for x in r),"of",len(r),"rows")
print("strictly improves among positive pair rows",sum(int(x['savings3'])>int(x['pair']) for x in r if int(x['pair'])>0),"of",sum(int(x['pair'])>0 for x in r))
