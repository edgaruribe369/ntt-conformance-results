"""Exact distinct-approver extrema for fixed local offsets near one common anchor.

Input is a trusted, prevalidated projection of one decision, never raw signature
material. All times are integer ticks. Offset ranges are inclusive. Authorization
windows are half-open. This is a research tool, not an authorization service.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path


def check(case):
    def require(ok):
        if not ok:
            raise ValueError('invalid policy projection')
    def interval(p):
        require(type(p) is list and len(p)==2 and all(type(x) is int for x in p)
                and p[0]<=p[1])
    require(type(case) is dict and set(case)=={'anchor','domains','receipts'})
    interval(case['anchor'])
    require(type(case['domains']) is list and case['domains'])
    for p in case['domains']:
        interval(p)
    require(type(case['receipts']) is list)
    for row in case['receipts']:
        require(type(row) is list and len(row)==5 and all(type(x) is int for x in row))
        g,i,t,a,b=row
        require(0<=g<len(case['domains']) and i>=0 and a<b)


def partition(case):
    """Build local segments [lo, hi], private count, shared bit mask."""
    check(case)
    locations=defaultdict(set)
    by=[[] for _ in case['domains']]
    for g,i,t,a,b in case['receipts']:
        locations[i].add(g)
        by[g].append((i,a-t,b-t))
    shared=sorted(i for i,groups in locations.items() if len(groups)>1)
    bits={i:1<<j for j,i in enumerate(shared)}
    out=[]
    for (a,b),rows in zip(case['domains'],by):
        ends=sorted({a,b+1}|{z for i,l,h in rows for z in (l,h) if a<z<=b})
        segments=[]
        for l,h in zip(ends,ends[1:]):
            active={i for i,s,t in rows if s<=l<t}
            mask=sum(bits.get(i,0) for i in active)
            segments.append((l,h-1,len(active)-mask.bit_count(),mask))
        out.append(segments)
    return shared,out


def lower(options,size):
    # Each option is (a feasible y, private count, active shared mask).
    best=None
    for allowed in range(size):
        cost=allowed.bit_count()
        ys=[]
        for group in options:
            entry=min(((p,y) for y,p,m in group if not m & ~allowed), default=None)
            if entry is None:
                break
            n,y=entry
            cost+=n
            ys.append(y)
        else:
            best=min(best,(cost,ys)) if best is not None else (cost,ys)
    return best


def upper(options,size):
    # Give each credited shared identity to one witnessing clock group.
    states={0:(0,[])}
    for group in options:
        gains=[max(((p,y) for y,p,m in group if not need & ~m),default=None)
               for need in range(size)]
        new={}
        for mask in range(size):
            part=mask
            while True:
                if gains[part] is not None and (mask^part) in states:
                    v,ys=states[mask^part]
                    p,y=gains[part]
                    candidate=v+p,ys+[y]
                    if mask not in new or candidate>new[mask]:
                        new[mask]=candidate
                if part==0:
                    break
                part=(part-1)&mask
        states=new
    return max((v+m.bit_count(),ys) for m,(v,ys) in states.items())


def solve(case,radius,quota):
    if type(radius) is not int or radius<0 or type(quota) is not int or quota<1:
        raise ValueError('radius must be nonnegative and quota positive')
    shared,parts=partition(case)
    if len(shared)>10:
        raise ValueError('research tool limited to ten shared identities')
    a,b=case['anchor']
    cuts=sorted({a,b+1}|{z for group in parts for l,h,_,_ in group
                         for z in (l-radius,h+radius+1) if a<z<=b})
    lows=[]
    highs=[]
    for x in cuts[:-1]:
        options=[[(max(l,x-radius),p,m) for l,h,p,m in group if l-radius<=x<=h+radius]
                 for group in parts]
        if not all(options):
            continue
        for dest,fn in ((lows,lower),(highs,upper)):
            n,ys=fn(options,1<<len(shared))
            dest.append((n,x,ys))
    if not lows:
        return {'status':'inconsistent'}
    L,U=min(lows),max(highs)
    def witness(w):
        n,x,ys=w
        ids=sorted({i for g,i,t,l,h in case['receipts'] if l<=t+ys[g]<h})
        if n!=len(ids):
            raise ArithmeticError('witness mismatch')
        return dict(count=n,anchor=x,offsets=ys,identities=ids)
    return dict(status='guaranteed' if L[0]>=quota else
                'impossible' if U[0]<quota else 'unresolved',
                minimum=witness(L),maximum=witness(U))


def radii(case):
    """Candidate onset radii for any fixed tuple of local states."""
    _,parts=partition(case)
    a,b=case['anchor']
    left={l for group in parts for l,_,_,_ in group}
    right={h for group in parts for _,h,_,_ in group}
    return sorted({max(0,l-b,a-h,(l-h+1)//2) for l in left for h in right})


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case',type=Path)
    cli.add_argument('--radius',required=True,type=int)
    cli.add_argument('--quota',required=True,type=int)
    cli.add_argument('--sweep',action='store_true',help='also evaluate all candidate radii')
    args=cli.parse_args()
    model=json.loads(args.case.read_text())
    out=solve(model,args.radius,args.quota)
    if args.sweep:
        out['sweep']=[dict(radius=r,**solve(model,r,args.quota)) for r in radii(model)]
    print(json.dumps(out,indent=2))
    raise SystemExit(0 if out['status']=='guaranteed' else 2)

