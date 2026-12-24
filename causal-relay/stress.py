# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Prespecified route-correlated receipt attenuation sensitivity.

The input rate values are factual; attenuations are counterfactual controls,
not observed outages. No system is contacted.
"""
import csv,sys
from itertools import product
from statistics import median
from causal import Step
from replay import rate_rows,solve_case


def main():
    rows=rate_rows()
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['start','pairing','load_percent','receipt_attenuation_percent',
                     'demand','full','lag3','blind'])
    for start,p,pct,severity in product(range(11),range(3),(60,90),(0,50,100)):
        positions=[(start+i)%11 for i in range(4)]
        order=[(0,1,2,3),(0,2,1,3),(0,3,1,2)][p]
        links=[positions[j] for j in order]
        base=[tuple(rows[(3*start+j)%31][e] for e in links) for j in range(12)]
        # Same modeled load at all attenuation levels.
        d=sum(min(r[0],r[1])+min(r[2],r[3]) for r in base)*pct//(12*100)
        paths=[]
        for choices in product(range(2),repeat=3):
            path=[Step(d,(0,)*4)]
            for t,r in enumerate(base):
                affected=choices[t//4]
                path.append(Step(d,tuple(x*(100-severity)//100 if e//2==affected else x for e,x in enumerate(r))))
            paths.append(path)
        caps=[solve_case(paths,name,delay)[0] for name,delay in [('full',0),('lag3',3),('blind',13)]]
        assert caps==sorted(caps)
        writer.writerow([start,p,pct,severity,d,*caps])


def summary(file):
    with open(file) as f:rows=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(f)]
    assert len(rows)==198
    for severity in (0,50,100):
        data=[r for r in rows if r['receipt_attenuation_percent']==severity]
        print('attenuation',severity,'n',len(data))
        for pct in (60,90):
            group=[r for r in data if r['load_percent']==pct]
            red=[100*(x['blind']-x['full'])/x['blind'] for x in group]
            lag=[100*(x['blind']-x['lag3'])/x['blind'] for x in group]
            print('load',pct,'median full/lag3/blind capacities',*(median(x[k] for x in group) for k in ('full','lag3','blind')))
            print(' paired reduction full/lag3 median',round(median(red),3),round(median(lag),3),'maximum full',round(max(red),3),'strict',sum(x>0 for x in red))


if __name__=='__main__':
    if len(sys.argv)==2:summary(sys.argv[1])
    else:main()
