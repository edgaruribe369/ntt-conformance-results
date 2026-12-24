"""Check prior-to-measurement sampling design against all short histories and partitions."""
# SPDX-License-Identifier: MIT
from collections import defaultdict
from itertools import accumulate, combinations
from random import Random
from check_drawdown import largest_loss, paths
from check_compressed import ceil_div


def same_gap_linear(a,b,rising,falling):
    """Largest extra drop inside the gap, using a monotone crossing."""
    start = a
    best = 0
    outside = rising[b]-rising[a]
    for j in range(a,b+1):
        target = rising[j]+falling[j]-outside
        while rising[start]+falling[start]<target:
            start += 1
        if start>a:
            best = max(best,rising[start-1]+outside-rising[j])
        best = max(best,falling[j]-falling[start])
    return best


def worst_loss_general(up,down,anchors,capacity):
    rising = tuple(accumulate(up,initial=0))
    falling = tuple(accumulate(down,initial=0))
    past = 0
    bound = 0
    for a,b in zip(anchors,anchors[1:]):
        peak = max(min(rising[i]-rising[a],falling[b]-falling[i])
                   for i in range(a,b+1))
        valley = max(min(falling[i]-falling[a],rising[b]-rising[i])
                     for i in range(a,b+1))
        same = max(min(falling[j]-falling[i],rising[i]-rising[a]+rising[b]-rising[j])
                   for i in range(a,b+1) for j in range(i,b+1))
        assert same == same_gap_linear(a,b,rising,falling)
        bound = max(bound, same, past+valley)
        past = max(past,peak)
    return min(capacity,bound)


def gap_effect(m,up,down):
    return max(min(k*up,(m-k)*down) for k in range(m+1))


def error_constant(lengths,up,down,capacity):
    largest_two = sorted((gap_effect(k,up,down) for k in lengths),reverse=True)[:2]
    return min(capacity,sum(largest_two))


def min_gaps(n,up,down,capacity,epsilon):
    if n==0:
        return 0
    if epsilon>=capacity or not up or not down:
        return 1

    def max_len(q):
        return ceil_div(q+1,up)+ceil_div(q+1,down)-1

    return min(max(1,1+ceil_div(n-max_len(epsilon-y),max_len(y)))
               for y in range(epsilon//2+1))


def anchors(n):
    for k in range(n):
        for cuts in combinations(range(1,n),k):
            yield (0,*cuts,n)


def check_variable():
    rng = Random(90785)
    checked = 0
    for _ in range(300):
        cap = rng.randrange(1,6)
        n = rng.randrange(1,7)
        up = [rng.randrange(cap+1) for i in range(n)]
        down = [rng.randrange(cap+1) for i in range(n)]
        realized = [(h,largest_loss(h)) for h in paths(cap,up,down)]
        for selection in anchors(n):
            loss = max(full-largest_loss(tuple(h[i] for i in selection)) for h,full in realized)
            assert loss == worst_loss_general(up,down,selection,cap)
            checked += 1
    return checked


def check_design():
    checked = 0
    for n in range(1,12):
        for up in range(5):
            for down in range(5):
                for capacity in range(1,7):
                    lower = defaultdict(lambda: n+1)
                    for s in anchors(n):
                        lengths = tuple(b-a for a,b in zip(s,s[1:]))
                        error = error_constant(lengths,up,down,capacity)
                        if n<=6:
                            assert error == worst_loss_general([up]*n,[down]*n,s,capacity)
                        lower[error] = min(lower[error], len(lengths))
                    for eps in range(capacity+1):
                        expected = min(count for error,count in lower.items() if error<=eps)
                        assert min_gaps(n,up,down,capacity,eps)==expected
                        checked += 1
    return checked


if __name__=='__main__':
    print(check_variable(),"variable-rate sampling error cases")
    print(check_design(),"minimax sample design cases")
