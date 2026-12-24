"""Trace-level stability study. These inputs are simulated, without new file reads."""
from io import StringIO
from csv import writer
from fractions import Fraction
from statistics import median
from study import demand,designs,metrics,TRACES
from pathlib import Path


def simulate():
    layouts=designs()
    out=StringIO()
    w=writer(out,lineterminator='\n')
    w.writerow(['zone','seed','design','bytes','baseline_bytes','savings_bytes'])
    for tag,start in [('repeat',100),('shift',200)]:
        all_costs={}
        for seed in range(start,start+32):
            trace=list(demand(seed,tag=='shift'))
            c=metrics(layouts['even16'],trace)[0]
            for name in ('middle','relaxed','free'):
                b=metrics(layouts[name],trace)[0]
                w.writerow([tag,seed,name,b,c,c-b])
                all_costs.setdefault(name,[]).append(100*Fraction(c-b,c))
        for name,values in all_costs.items():
            print(tag,name,'percent saved, min median max',
                  [round(float(v),3) for v in (min(values),median(values),max(values))],
                  'wins',sum(v>0 for v in values))
    for name in ('middle','free'):
        gain,loss=[metrics(layouts['even16'],TRACES[t])[0]-
                   metrics(layouts[name],TRACES[t])[0] for t in ('repeat','shift')]
        print(name,'break-even shifted share',Fraction(gain,gain-loss))
    return out.getvalue()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    assert simulate()==Path(__file__).with_name('sensitivity.csv').read_text()

