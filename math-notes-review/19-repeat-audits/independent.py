"""Independent audit of both clustered examples, without a game optimizer.

The probability calculation here uses actual sample masks inside archives.
The small case sums literal archive permutations. The large case evaluates
a permanent by inclusion-exclusion, grouping columns of the same type.
"""
from collections import Counter
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
import json
from math import comb, factorial, prod
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def parse(name):
    return tuple(tuple(map(int,word)) for word in name.split())


def reverse(rows):
    return tuple((b,a,c) for a,b,c in rows)


def key(rows):
    return min(tuple(sorted(rows)),tuple(sorted(reverse(rows))))


@lru_cache(None)
def masks(n,k):
    return tuple(i for i in range(1<<n) if i.bit_count()==k)


@lru_cache(None)
def attempts(n,s):
    a,b,c=s
    return tuple((u,v) for u in masks(n,a) for v in masks(n,b) if (u&v).bit_count()==c)


@lru_cache(None)
def clean(n,s,x):
    # By symmetry we can fix any single pair of defect masks of type x.
    f,g=attempts(n,x)[0]
    return sum(1 for u,v in attempts(n,s) if not (u&f or v&g))


def daily(k=None):
    allrows=list(product(range(4),repeat=4))
    if k is not None:
        return [t for t in allrows if sum(t)==k]
    def fits(t):
        return max(t)<=3 and sum(a+2*(a>0) for a in t)<=11
    # Keep profiles to which no one extra unit can be added within budget.
    return [t for t in allrows if fits(t) and not any(
        fits(t[:i]+(t[i]+1,)+t[i+1:]) for i in range(4))]


def grid(k=None):
    canonical=set()
    for first,second in product(daily(k),repeat=2):
        overlaps=[set((u&v).bit_count() for u in masks(4,a) for v in masks(4,b))
                  for a,b in zip(first,second)]
        for j in product(*overlaps):
            canonical.add(key(tuple(zip(first,second,j))))
    return sorted(canonical)


def explicit(s,x):
    # Orient both ways and use all 24 bijections, including repeated shapes.
    den=48*prod(len(attempts(4,r)) for r in s)
    top=0
    for rows in (s,reverse(s)):
        matrix=[[clean(4,a,b) for b in x] for a in rows]
        for i,j,k,l in permutations(range(4)):
            top+=matrix[0][i]*matrix[1][j]*matrix[2][k]*matrix[3][l]
    return Q(top,den)


def verify_small():
    record=json.loads((ROOT/'frontier.json').read_text())
    rows,cols=grid(),grid(3)
    assert rows==list(map(parse,record['row_ids']))
    assert cols==list(map(parse,record['column_ids']))
    matrix=[[explicit(s,x) for x in cols] for s in rows]
    # The production formula is called only for this elementwise comparison.
    from paired import risk
    for s,line in zip(rows,matrix):
        assert line==[risk(4,s,x) for x in cols]
    stable={j for j,x in enumerate(cols) if all(a==b==h for a,b,h in x)}
    bounds={}
    for data in record['lower']:
        beta,value=Q(data['beta']),Q(data['value'])
        law=Counter()
        for i,j,p in data['pairs']:
            assert i in stable and 0<=j<len(cols) and Q(p)>0
            law[i]+=(1-beta)*Q(p)
            law[j]+=beta*Q(p)
        assert min(law.values())>=0 and sum(law.values())==1
        assert sum(w for j,w in law.items() if j not in stable)<=beta
        assert min(sum(line[j]*p for j,p in law.items()) for line in matrix)==value
        bounds[beta]=value,law
    def costs(weights):
        assert sum(weights.values())==1 and min(weights.values())>=0
        y=[sum(p*matrix[i][j] for i,p in weights.items()) for j in range(len(cols))]
        return max(y[j] for j in stable),max(y)
    end=Q(0)
    target=Q(1,20)
    crossing=[]
    for piece in record['upper']:
        lo,hi=map(Q,(piece['left'],piece['right']))
        assert end==lo<hi<=1
        a,b=costs({int(i):Q(w) for i,w in piece['weights'].items()})
        assert a==Q(piece['stable']) and b==Q(piece['unrestricted'])
        for beta in lo,hi:
            assert a+(b-a)*beta==bounds[beta][0]
        if bounds[lo][0]<=target<bounds[hi][0]:
            beta=(target-a)/(b-a)
            # Interpolate feasible failure laws and test every row directly.
            theta=(beta-lo)/(hi-lo)
            law=[(1-theta)*bounds[lo][1][j]+theta*bounds[hi][1][j] for j in range(len(cols))]
            assert min(law)>=0 and sum(law)==1
            assert sum(p for j,p in enumerate(law) if j not in stable)<=beta
            assert min(sum(p*v for p,v in zip(law,line)) for line in matrix)==target
            crossing.append(beta)
            print('5% dual at threshold',[(j,str(p)) for j,p in enumerate(law) if p])
        end=hi
    assert end==1 and crossing==[Q(8,45)]
    # A different simple upper certificate using the three implemented plans.
    sampler={'020 120 200 210':Q(4,7),'000 110 220 220':Q(1,7),'020 110 200 220':Q(2,7)}
    a,b=costs({rows.index(parse(name)):v for name,v in sampler.items()})
    assert a+crossing[0]*(b-a)==target
    print('Small rows, columns, payoffs, endpoints, threshold, sampler costs:',
          len(rows),len(cols),len(rows)*len(cols),len(bounds),crossing[0],a,b)


def histories():
    shapes=[(a,b,h) for a,b in product(range(6),repeat=2) if a+b
            for h in range(max(0,a+b-8),min(a,b)+1)]
    def add(left,right,lower,built):
        if not left+right:
            yield key(built+((0,0,0),)*(10-len(built)))
            return
        for index in range(lower,len(shapes)):
            a,b,h=shapes[index]
            if a<=left and b<=right:
                yield from add(left-a,right-b,index,built+((a,b,h),))
    return set(add(5,5,0,()))


@lru_cache(None)
def factors(plan):
    """Subsets of the sample columns, coalescing equal column counts."""
    freq=Counter(plan)
    den=factorial(len(plan))*prod(len(attempts(8,s)) for s in plan)
    terms=[]
    for counts in product(*(range(v+1) for v in freq.values())):
        sign=(-1)**(len(plan)-sum(counts))
        mult=prod(comb(v,k) for v,k in zip(freq.values(),counts))
        subset=tuple((s,k) for s,k in zip(freq,counts) if k)
        if subset:
            terms.append((sign*mult,subset))
    return den,terms


@lru_cache(None)
def row_sum(subset,x):
    return sum(k*clean(8,s,x) for s,k in subset)


@lru_cache(None)
def permanent(plan,history):
    # Ryser inclusion-exclusion forces every sample column to be used once.
    den,terms=factors(plan)
    freq=Counter(history)
    top=sum(coeff*prod(row_sum(subset,x)**k for x,k in freq.items())
            for coeff,subset in terms)
    assert 0<=top<=den
    return Q(top,den)


def verify_large():
    # Freeze the published implementation weights without calling its solver.
    profiles={
        '050 430 430 440 440 440 440 440 520 520':Q(26880,39421),
        '050 440 440 440 440 440 440 440 440 500':Q(2940,39421),
        '330 330 330 330 330 440 440 440 440 440':Q(3656,39421),
        '150 250 430 430 430 430 430 430 430 440':Q(2440,39421),
        '020 440 440 440 440 440 440 440 520 530':Q(35,118263),
        '150 330 330 430 430 430 430 440 440 440':Q(10480,118263),
    }
    rotate={parse(s):p for s,p in profiles.items()}
    fresh={tuple((int(k),0,0) for k in s):w for s,w in
           [('5543333333',Q(1458431,2319508)),('5555543330',Q(861077,2319508))]}
    assert sum(rotate.values())==sum(fresh.values())==1
    for plan in list(rotate)+list(fresh):
        assert len(plan)==10
        for date in (0,1):
            assert sum(t[date]+3*(t[date]>0) for t in plan)<=65
            assert all(t[date]<=5 and sum(t)<=8 for t in plan)
    def single(x,date):
        ids=tuple(sorted((t[date],0,0) for t in x))
        return sum(p*permanent(plan,ids) for plan,p in fresh.items())
    unseen=histories()
    worst=[Q(0)]*6
    baseline=[Q(0)]*6
    n=0
    with (ROOT/'large.csv').open() as f:
        for record in csv.DictReader(f):
            x=parse(record['history'])
            unseen.remove(x)
            n+=1
            change=5-sum(h for a,b,h in x)
            assert int(record['changes'])==change
            y=sum(p*(permanent(s,x)+permanent(s,reverse(x)))/2 for s,p in rotate.items())
            z=single(x,0)*single(x,1)
            assert y==Q(record['coordinated']) and z==Q(record['independent'])
            for cap in range(change,6):
                worst[cap]=max(worst[cap],y)
                baseline[cap]=max(baseline[cap],z)
    assert not unseen and n==718
    assert worst[0]==Q(1,315368) and baseline==[Q(108951,2319508)**2]*6
    print('Large paired histories, coordinated and independent costs checked:',n,2*n)
    print('Coordinated worst by change allowance',list(map(str,worst)))
    print('Independent worst for every allowance',baseline[0])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    verify_small()
    verify_large()
