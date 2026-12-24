"""Sharp upper bound on guaranteed count from a fixed set of exclusion intervals."""
from quota import check


def report(case,offsets,wide):
    check(case)
    dom=case['domains']
    if len(offsets)!=len(dom) or not all(type(y) is int and a<=y<=b
                                       for y,(a,b) in zip(offsets,dom)):
        raise ValueError('invalid independent witness')
    kept={i for g,i,t,a,b in case['receipts'] if a<=t+offsets[g]<b}
    supports={}
    intervals=[d[:] for d in dom] if wide else [[y,y] for y in offsets]
    for g,i,t,a,b in case['receipts']:
        supports.setdefault(i,set()).add(g)
        if i in kept:
            continue
        if offsets[g]<a-t:
            intervals[g][1]=min(intervals[g][1],a-t-1)
        else:
            intervals[g][0]=max(intervals[g][0],b-t)
    return case['anchor'],dom,kept,supports,intervals


def bound(summary,r):
    (a,b),dom,kept,supports,intervals=summary
    if type(r) is not int or r<0:
        raise ValueError('bad radius')
    a=max(a,max(l-r for l,h in dom))
    b=min(b,min(h+r for l,h in dom))
    if a>b:
        return None
    events={a:0}
    for i,groups in supports.items():
        if i in kept:
            continue
        lo=max(a,max(intervals[g][0]-r for g in groups))
        hi=min(b,min(intervals[g][1]+r for g in groups))
        if lo<=hi:
            events[lo]=events.get(lo,0)+1
            events[hi+1]=events.get(hi+1,0)-1
    best=active=0
    for x in sorted(events):
        active+=events[x]
        best=max(best,active)
    return len(supports)-best


def saturate(summary):
    """Realize the largest possible guaranteed count for the retained evidence."""
    anchor,dom,kept,supports,intervals=summary
    rows=[]
    for i,groups in supports.items():
        for g in groups:
            a,b=dom[g]
            l,h=intervals[g]
            if i in kept:
                rows.append([g,i,0,a,b+1])
            else:
                if a<l:
                    rows.append([g,i,0,a,l])
                if h<b:
                    rows.append([g,i,0,h+1,b+1])
                if (a,b)==(l,h):
                    rows.append([g,i,0,b+1,b+2])
    return dict(anchor=anchor,domains=dom,receipts=rows)

