# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent tiny-instance checks. Run alongside envelope.py or pass its folder."""
import itertools
import json
import random
import sys

if __name__ == '__main__' and len(sys.argv)>1:
    sys.path.insert(0,sys.argv[1])
import envelope


def feasible(times, seq, rules):
    # Violated windows can move right to their earliest selected timestamp.
    return all(sum(times[i]<=times[j]<times[i]+width for j in seq)<=cap
               for cap,width in rules for i in seq)


def subsets(n):
    for bits in itertools.product((0,1), repeat=n):
        yield tuple(i for i,b in enumerate(bits) if b)


def oracle(times, baseline, eligible, price, rules, threshold=None, recovery=None):
    """Unroll signed ledger balances. All rows atomic, time windows half-open.
    Debit price per event once. Optional recovery[i] returns that debit on a
    later row (n means never). Subtract threshold[r] only at inclusive end r.
    """
    n = len(times)
    h = [0]*n if threshold is None else threshold
    due = [n]*n if recovery is None else recovery
    if n>16 or not (len(h)==len(due)==len(eligible)==len(baseline)==n):
        raise ValueError('shape or oracle size')
    if price<0 or any(not i<d<=n for i,d in enumerate(due)):
        raise ValueError('charge or repayment')
    best,witness,count = 0,None,0
    table = [[None]*n for _ in range(n)]
    for chosen in subsets(n):
        if any(not eligible[i] for i in chosen) or not feasible(times,chosen,rules):
            continue
        count += 1
        ledger = list(baseline)
        for i in chosen:
            ledger[i] += price
            if due[i] < n:
                ledger[due[i]] -= price
        for l in range(n):
            for r in range(l,n):
                val = sum(ledger[l:r+1])-h[r]
                if table[l][r] is None or val>table[l][r]:
                    table[l][r] = val
                if val>best:
                    best,witness = val,dict(first=l,last=r,chosen=chosen)
    return dict(peak=best,witness=witness,signed=table,feasible=count,enumerated=1<<n)


def by_interval(times, baseline, eligible, price, rules, threshold, recovery):
    """Check optional delayed receipts with an independent greedy construction."""
    n = len(times)
    table = [[None]*n for _ in range(n)]
    for l in range(n):
        for r in range(l,n):
            seq = []
            for i in range(l,r+1):
                if eligible[i] and recovery[i]>r and all(
                    len(seq)<k or times[i]-times[seq[-k]]>=w for k,w in rules):
                    seq.append(i)
            table[l][r] = sum(baseline[l:r+1])+price*len(seq)-threshold[r]
    return table


def point_input(t,b,m,price,rules,h):
    p = list(itertools.accumulate(b,initial=0))
    ids = [i for i in range(len(t)) if m[i]]
    a = [price-min(p[:i+1]) for i in ids]
    v = [price+max(p[r+1]-h[r] for r in range(i,len(t))) for i in ids]
    single = max([0]+[p[r+1]-h[r]-min(p[:r+1]) for r in range(len(t))]
                 +[x+y-price for x,y in zip(a,v)])
    return [t[i] for i in ids],a,v,price,single,rules


def trial(t,a,v,price,single,base,gap,k,width,more=()):
    if len(t)>16:
        raise ValueError('oracle size')
    args = t,a,v,price,single
    short = [(1,gap)]
    long = [(1,base),(k,width)]
    rules = short+long+list(more)
    best,depth,spaced = single,0,single
    sset,lset = set(),set()
    def key(seq):
        return seq[0],seq[-1],len(seq)
    def value(key):
        i,j,n = key
        return a[i]+v[j]+(n-2)*price
    for seq in subsets(len(t)):
        if feasible(t,seq,rules):
            depth = max(depth,len(seq))
            if len(seq)>1:
                best = max(best,value(key(seq)))
        if len(seq)<2:
            continue
        if feasible(t,seq,short):
            sset.add(key(seq))
            spaced = max(spaced,value(key(seq)))
        if feasible(t,seq,long):
            lset.add(key(seq))
    bound = max([single]+[value(x) for x in sset & lset])
    def verify(cert,rules,target):
        if cert:
            if (len(cert)<2 or sorted(set(cert))!=cert or min(cert)<0 or max(cert)>=len(t)
                or not feasible(t,cert,rules) or value(key(cert))!=target):
                raise AssertionError((args,cert,rules,target))
        elif target!=single:
            raise AssertionError(('missing certificate',args,rules,target))
    val,seq,d = envelope.solve(*args,rules)
    b,s,l = envelope.pair_bounds(*args,base,gap,k,width)
    verify(seq,rules,best)
    verify(s,short,bound)
    verify(l,long,bound)
    if bool(s)!=bool(l) or (s and key(s)!=key(l)):
        raise AssertionError(('pair mismatch',s,l))
    if (val,d,b,envelope.separation(*args,gap))!=(best,depth,bound,spaced):
        raise AssertionError((args,rules,best,val,depth,d,bound,b))
    return dict(joint=val,relaxed=b,short=spaced,certificate=seq,
                short_certificate=s,long_certificate=l)


def check():
    out = {'ledger_cases':0,'ledger_histories':0,'ledger_feasible':0,
           'repayment_cases':0,'repayment_intervals':0,
           'endpoint_cases':0,'endpoint_histories':0,'strict_relaxations_two_rules':0,
           'two_rule_cases':0}
    def check_point(*args):
        ref = oracle(*args)
        val = envelope.solve(*point_input(*args))[0]
        if val!=ref['peak']:
            raise AssertionError((args,ref,val))
        out['ledger_cases']+=1
        out['ledger_histories']+=ref['enumerated']
        out['ledger_feasible']+=ref['feasible']
    def check_endpoint(*args):
        r = trial(*args)
        out['endpoint_cases']+=1
        out['endpoint_histories']+=1<<len(args[0])
        if len(args)==9:
            out['two_rule_cases']+=1
            out['strict_relaxations_two_rules']+=int(r['joint']<r['relaxed'])
        return r
    for n in range(1,5):
        for gaps in itertools.product((1,3), repeat=n-1):
            t = tuple(itertools.accumulate((0,)+gaps))
            for m in itertools.product((0,1), repeat=n):
                for b in itertools.product((-2,1), repeat=n):
                    for rules in [(),((1,2),),((1,2),(2,5)),((1,3),(2,5),(3,9))]:
                        check_point(t,b,m,3,rules,[i%3 for i in range(n)])
    out['exhaustive_ledger_grid'] = out['ledger_cases']
    # Complete gap grid with isolated short and long restrictions.
    for n in range(1,7):
        for gaps in itertools.product((1,2,3),repeat=n-1):
            t = tuple(itertools.accumulate((0,)+gaps))
            for k in (2,3):
                for width in (4,5,6,7):
                    check_endpoint(t,[1]*n,[1]*n,1,1,1,2,k,width)
    out['exhaustive_endpoint_grid'] = out['endpoint_cases']
    rng = random.Random(444336)
    for step in range(2000):
        n = rng.randint(0,9)
        t = tuple(itertools.accumulate(rng.randint(1,4) for _ in range(n)))
        b = [rng.randint(-9,8) for _ in t]
        h = [rng.randint(-3,9) for _ in t]
        m = [rng.randrange(4)>0 for _ in t]
        price = rng.randint(0,10)
        k,width = rng.randint(1,7),rng.randint(0,18)
        base = rng.randint(0,3)
        gap = base+rng.randint(0,4)
        more = [(rng.randint(1,6),rng.randint(0,20)) for _ in range(step%4)]
        rules = [(1,gap),(k,width)]+more
        check_point(t,b,m,price,rules,h)
        args = (t,[rng.randint(-9,8) for _ in t],[rng.randint(-9,8) for _ in t],
                price,rng.randint(-5,8),base,gap,k,width)
        check_endpoint(*args)
        if more:
            check_endpoint(*args,more)
        due = [rng.randint(i+1,n) for i in range(n)]
        args = (t,b,m,price,rules,h,due)
        if by_interval(*args)!=oracle(*args)['signed']:
            raise AssertionError(args)
        out['repayment_cases']+=1
        out['repayment_intervals']+=n*(n+1)//2
    out['gap_example'] = trial([0,1,3,5,7],[1]*5,[1]*5,1,1,1,2,2,5)
    # Every gap of width five decouples neighboring blocks. Net service
    # between blocks pays off the joint peak, leaving relaxed errors to accrue.
    out['block_family'] = []
    for blocks in (1,2,4,8,16,32,64):
        t = [12*j+x for j in range(blocks) for x in (0,1,3,5,7,8)]
        b = [0,0,0,0,0,-3]*blocks
        m = [1,1,1,1,1,0]*blocks
        args = point_input(t,b,m,1,[(1,2),(2,5)],[0]*len(t))
        exact = envelope.solve(*args)[0]
        bound = envelope.pair_bounds(*args[:-1],1,2,2,5)[0]
        if (exact,bound)!=(3,blocks+3):
            raise AssertionError((blocks,exact,bound))
        if blocks<=2:
            trial(*args[:-1],1,2,2,5)
            if oracle(t,b,m,1,args[-1])['peak']!=3:
                raise AssertionError(blocks)
        out['block_family'].append(dict(blocks=blocks,joint=exact,relaxed=bound))
    ledger = (range(6),[0]*6,[1]*6,10,[(2,3)])
    out['permanent'] = oracle(*ledger)['peak']
    out['deferred'] = oracle(*ledger,None,[2,3,4,5,6,6])['peak']
    return out


if __name__ == '__main__':
    print(json.dumps(check(),indent=2))
