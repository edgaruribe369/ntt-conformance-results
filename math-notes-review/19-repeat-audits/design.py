"""Precommit two dates for the 4x4 or 10x8 research fixtures; no archive I/O."""
import argparse
import json
from math import lcm
from random import Random
from functools import lru_cache
from fractions import Fraction as Q
from paired import compact,solve
from large import profile
from frontier import ROWS,COLS,M,PAIRS,evaluate,payoff,game,matrix,ARGS

SMALL=('reuse','fresh','fixed','persist2','persist1','robust','disjoint')
LARGE=('fresh80','rotate80')


@lru_cache(None)
def plans(name):
    if name=='rotate80':
        return profile()
    if name in ('reuse','fresh','fresh80'):
        return solve(*(ARGS if name!='fresh80' else (10,8,3,5,65,5)))[1]
    if name=='robust':
        return {((0,2,0),(1,2,0),(2,0,0),(2,1,0)):Q(4,7),
                ((0,0,0),(1,1,0),(2,2,0),(2,2,0)):Q(1,7),
                ((0,2,0),(1,1,0),(2,0,0),(2,2,0)):Q(2,7)}
    required={'fixed':3,'persist2':2,'persist1':1,'disjoint':0}[name]
    idx=[j for j,x in enumerate(COLS) if sum(h for _,_,h in x)>=required]
    ii=[i for i,t in enumerate(ROWS) if name!='disjoint' or sum(h for _,_,h in t)==0]
    v,p,_=game([[M[i][j] for j in idx] for i in ii])
    return {ROWS[ii[i]]:w for i,w in p.items()}


def choose(dist,rng):
    den=lcm(*(w.denominator for w in dist.values()))
    ticket=rng.randrange(den)
    for t,w in dist.items():
        ticket-=int(w*den)
        if ticket<0:
            return t
    raise ValueError('invalid distribution')


def draw(name,rng):
    n=8 if name in LARGE else 4
    dist=plans(name)
    if name in ('fresh','fresh80','reuse'):
        def single():
            depths=list(choose(dist,rng))
            rng.shuffle(depths)
            return tuple(sorted(i*n+j for i,z in enumerate(depths) for j in rng.sample(range(n),z)))
        first=single()
        return (first,first if name=='reuse' else single())
    days=[[],[]]
    blocks=list(choose(dist,rng))
    rng.shuffle(blocks)
    for i,(a,b,c) in enumerate(blocks):
        units=list(range(i*n,(i+1)*n))
        rng.shuffle(units)
        days[0]+=units[:a]
        days[1]+=units[:c]+units[a:a+b-c]
    if rng.randrange(2):
        days.reverse()
    return tuple(tuple(sorted(day)) for day in days)


def validate(name,days):
    m,n,setup,cap,budget,k=(10,8,3,5,65,5) if name in LARGE else ARGS
    if not isinstance(days,(list,tuple)) or len(days)!=2:
        raise ValueError('two dates required')
    for day in days:
        if not day or not all(type(x) is int and 0<=x<m*n for x in day) or len(day)!=len(set(day)):
            raise ValueError('invalid slots')
        counts=[sum(x//n==i for x in day) for i in range(m)]
        if max(counts)>cap or len(day)+setup*sum(c>0 for c in counts)>budget:
            raise ValueError('cap or budget exceeded')


def adjudicate(manifest,events):
    """A missing, conflicting or unexpected observation can never produce a clean report."""
    expected={(d,i) for d,items in enumerate(manifest) for i in items}
    seen={}
    for d,i,status in events:
        if (type(d) is not int or type(i) is not int or (d,i) not in expected or
            status not in ('current','stale') or seen.get((d,i),status)!=status):
            return 'inconsistent'
        seen[d,i]=status
    if 'stale' in seen.values():
        return 'detected'
    return 'clean' if expected and set(seen)==expected else 'pending'


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('design',choices=SMALL+LARGE)
    parser.add_argument('--seed',type=int,required=True)
    parser.add_argument('--events',help='JSON array of [date, slot, current|stale] for this seed')
    args=parser.parse_args()
    days=draw(args.design,Random(args.seed))
    validate(args.design,days)
    print(json.dumps(dict(design=args.design,seed=args.seed,dates=days)))
    if args.events:
        with open(args.events) as f:
            print(adjudicate(days,json.load(f)))
