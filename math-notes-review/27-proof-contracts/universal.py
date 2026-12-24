"""One fixed cover versus a size-specific cache at every possible batch size."""
from collections import Counter
import argparse
import json
from contracts import Layout, branches, excess, height


def close(perfect, targets):
    """Least feasible split counts dominating target rewards, or None."""
    roots_by_width = Counter(perfect)
    carry = 0
    splits = []
    for t,v in enumerate(targets):
        q = max(v,carry)
        splits.append(q)
        roots = roots_by_width[1 << (t+1)]
        carry = max(0, (q-roots+1)//2)
    return None if carry else tuple(splits)


def budgeted(n,m):
    """Minimum positive-part sums at each nonnegative integer threshold."""
    if type(n) is not int or type(m) is not int or not 1<=m<=n:
        raise ValueError('require 1 <= slots <= records')
    h = height(n)
    best = [excess(n,t) for t in range(h)]
    for roots,tail in branches(n):
        spare = m-len(roots)-int(bool(tail))
        if spare < 0:
            break
        for t in range(h):
            avail = sum(w >> (t+1) for w in roots)
            lo,hi = 0,min(avail,spare)+1
            while lo+1<hi:
                u = (lo+hi)//2
                counts = close(roots,[0]*t+[u]+[0]*(h-t-1))
                if counts is not None and sum(counts)<=spare:
                    lo = u
                else:
                    hi = u
            best[t] = min(best[t],avail+excess(tail,t)-lo)
    return tuple(best)+(0,)


def universal(n,m,slack=0):
    if type(slack) is not int or slack<0:
        raise ValueError('slack must be a nonnegative digest count')
    e = budgeted(n,m)
    result = None
    for roots,tail in branches(n):
        needed = [sum(w >> (t+1) for w in roots)+excess(tail,t)-v-slack
                  for t,v in enumerate(e[:-1])]
        counts = close(roots,needed)
        if counts is None:
            continue
        current = Layout(roots,tail,counts)
        if result is None or current.slots<result.slots:
            result = current
    if result is None:
        raise ArithmeticError('all singleton layout missing')
    return result


def perfect(h,m):
    """Closed expression for power-of-two sizes. Return count and depth profile."""
    if type(h) is not int or type(m) is not int or h<0 or not 1<=m<=1<<h:
        raise ValueError('invalid height or slots')
    p = []
    for d in range(h):
        lo,hi = 0, min(m,1<<d)+1
        while lo+1<hi:
            a = (lo+hi)//2
            if 2*a+d-(a-1).bit_count() <= m:
                lo = a
            else:
                hi = a
        p.append(lo)
    return 1+sum(p),p


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records',type=int)
    parser.add_argument('slots',type=int)
    parser.add_argument('--slack',type=int,default=0)
    args = parser.parse_args()
    try:
        c = universal(args.records,args.slots,args.slack)
        print(json.dumps(dict(required_slots=c.slots, installed_bytes_at_32=32*c.slots,
                              perfect=c.perfect,unsplit_tail=c.tail,splits=c.splits,
                              offsets=c.offsets()),indent=2))
    except ValueError as err:
        parser.error(str(err))
