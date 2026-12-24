"""Compute optimal layouts from a linear report of distinct pages within each query."""
from pathlib import Path
from itertools import accumulate
from io import StringIO
import csv
from layout import pages, prices, rank, choose, summarize


ROOT = Path(__file__).resolve().parent
TRACE = ROOT.parent/'26-range-contracts'/'trace'
SAMPLES = ('fit','shift','holdout')


def table(header,rows):
    f=StringIO()
    w=csv.writer(f,lineterminator='\n')
    w.writerow(header.split(','))
    w.writerows(rows)
    return f.getvalue()


def workloads():
    groups={s:list(pages([TRACE/(s+'.csv')],128)) for s in SAMPLES}
    return dict(**groups,pooled=groups['fit']+groups['shift'],all=sum(groups.values(),[]))


def measured(groups,widths):
    cuts=list(accumulate(widths,initial=0))
    intervals=[set(range(a,b)) for a,b in zip(cuts,cuts[1:])]
    payments=[(4096*len(block)+16)*sum(not group.isdisjoint(block) for group in groups)
              for block in intervals]
    return sum(payments)


def designs():
    sets=workloads()
    for name in ('fit','shift','pooled','all'):
        original=prices(128,16,4096,16,sets[name])
        data=summarize(original,128,16,16,'transfer')
        for k in (10,16,32):
            result=choose(data,k)
            w=result['widths']
            assert measured(sets[name],w)==result['bytes']
            yield name+str(k),w
    yield 'equal16',(8,)*16
    yield 'equal32',(4,)*32


def prediction():
    sets=workloads()
    return table('design,chunks,fit,shift,holdout,layout',
                 [(name,len(w),*(measured(sets[s],w) for s in SAMPLES),' '.join(map(str,w)))
                  for name,w in designs()])


def ranks():
    return table('k,intervals,positions,increments,prices,choice',
                 [(k,*rank(128,16,k).values()) for k in range(8,129)])


if __name__=='__main__':
    print(prediction(),end='')
