"""Exact decoding when possible coded rows have a greatest member."""
from itertools import product
from model import CAP,W,R,payload,vector_sum,verdict
from flow import decide

ROWS=tuple(tuple(product(*(range(a+1) for a in cap))) for cap in CAP)


def reduced(store,cols=(0,1)):
    """Evaluate one exact bound by replacing locally dominated rows."""
    maxknown=[0,0,0]
    delta=[0,0,0]
    box=[]
    bounds=[]
    for w in W:
        lo,hi=0,sum(CAP[w])
        if (w,'B') in store:
            lo=2*store[w,'B'][0]
            hi=min(hi,lo+1)
        if (w,'E') in store:
            n=store[w,'E'][0]
            lo,hi=max(lo,n),min(hi,n)
        if (w,'C') not in store and (w,'F') not in store:
            box.append(CAP[w])
            bounds.append((lo,hi))
            continue
        rows=[x for x in ROWS[w] if lo<=sum(x)<=hi]
        if (w,'F') in store:
            rows=[x for x in rows if x==store[w,'F']]
        if (w,'C') in store:
            c=store[w,'C']
            rows=[x for x in rows if all(payload('C',x)[j]==c[j] for j in cols)]
        if not rows:
            return 'inconsistent',None
        high=tuple(map(max,zip(*rows)))
        if high not in rows:
            raise ValueError('no greatest row, use a general solver')
        for i in W:
            maxknown[i]+=high[i]
            delta[i]+=high[i]-min(x[i] for x in rows)
    if not box:
        deficit=sum(max(0,r-a) for a,r in zip(maxknown,R))
        minimum=maxknown
    else:
        out=decide(maxknown,R,box,bounds)
        deficit=out['deficit']
        minimum=out['minimum']
        if deficit is None:
            return 'inconsistent',None
    if deficit:
        return 'fail',deficit
    return ('pass' if all(z-d>=r for z,d,r in zip(minimum,delta,R)) else 'pending'),0


def check():
    # All subsets that contain C, both codes separately and together.
    for w in W:
        for cols in ((0,),(1,),(0,1)):
            for present in product((0,1),repeat=3):
                groups={}
                for x in ROWS[w]:
                    obs=(tuple(payload('C',x)[i] for i in cols),
                         *(payload(k,x) for k,y in zip('BEF',present) if y))
                    groups.setdefault(obs,[]).append(x)
                for rows in groups.values():
                    assert tuple(map(max,zip(*rows))) in rows
    for rows in product(*ROWS):
        x=vector_sum(rows)
        ans=verdict(x),sum(max(r-v,0) for r,v in zip(R,x))
        for kinds in ('BC','EC','F'):
            stores={(w,k):payload(k,rows[w]) for w in W for k in kinds}
            assert reduced(stores)==ans
    assert reduced({(0,'C'):(255,255,0)})==('inconsistent',None)
    print('All coded row fibers have maxima. All 4,608 matrices checked with BC, EC and F.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check()
