"""Independent tests for compressed constant-rate gaps and optimal sample retention."""
# SPDX-License-Identifier: MIT
from itertools import combinations, groupby
from random import Random
from check_drawdown import envelopes, largest_loss, linear_bound, paths


def upper_between(a,b,length,capacity,rise,fall):
    """Highest value between two fixed points."""
    indices = [0,length]
    if rise+fall:
        before = (b-a+fall*length)//(rise+fall)
        indices += [min(length,max(0,k)) for k in (before,before+1)]
    return max(min(capacity,a+k*rise,b+(length-k)*fall) for k in indices)


def ceil_div(n,d):
    return -((-n)//d)


def fall_fits(a,b,length,capacity,rise,fall,loss):
    """Shortest possible trip a -> peak -> trough -> b at prescribed loss."""
    if loss==0:
        return a<=b<=a+rise*length
    if not fall or loss>capacity:
        return False
    low = max(0,loss-a)
    high = min(b+loss-a,capacity-a)
    if low>high:
        return False
    total_rise = b-a+loss
    if rise==0:
        return total_rise==0 and ceil_div(loss,fall)<=length
    remainder = total_rise%rise
    first_multiple = ceil_div(low,rise)*rise
    least_steps = ceil_div(total_rise,rise)
    if first_multiple>high:
        # Every candidate lies strictly within one residue block.
        if remainder==0 or high%rise<remainder:
            least_steps += 1
    return ceil_div(loss,fall)+least_steps<=length


def gap(a,b,length,capacity,rise,fall):
    """Return lower, upper, and maximum drawdown for the gap."""
    assert b-a<=rise*length and a-b<=fall*length
    lo = max(0,a-b)
    hi = min(capacity,fall*length)
    while lo<hi:
        loss = (lo+hi+1)//2
        if fall_fits(a,b,length,capacity,rise,fall,loss):
            lo = loss
        else:
            hi = loss-1
    high = upper_between(a,b,length,capacity,rise,fall)
    low = capacity-upper_between(capacity-a,capacity-b,length,capacity,fall,rise)
    return (low,high,lo)


def choose(samples,capacity,rise,fall,limit):
    """Fewest retained readings with the first and last mandatory."""
    count = len(samples)
    blocks = {(i,j):gap(x_i,x_j,t_j-t_i,capacity,rise,fall)
              for i,(t_i,x_i) in enumerate(samples)
              for j,(t_j,x_j) in enumerate(samples) if j>i}
    active = {0:samples[0][1]}
    if count==1:
        return 1
    for used in range(1,count):
        next_peaks = {}
        for end, peak in active.items():
            for candidate in range(end+1,count):
                low,high,internal = blocks[end,candidate]
                if internal>limit or peak-low>limit:
                    continue
                cost = max(peak,high)
                if candidate not in next_peaks or cost<next_peaks[candidate]:
                    next_peaks[candidate] = cost
        if (count-1) in next_peaks:
            return used+1
        active = next_peaks
    return None


def check_all_gaps():
    count = 0
    for capacity in range(1,6):
        for rise in range(capacity+1):
            for fall in range(capacity+1):
                for length in range(1,6):
                    feasible = sorted(paths(capacity,[rise]*length,[fall]*length),
                                      key=lambda h: (h[0],h[-1]))
                    for (a,b), word in groupby(feasible,key=lambda h:(h[0],h[-1])):
                        word = list(word)
                        want = (min(min(w) for w in word),max(max(w) for w in word),
                                max(largest_loss(w) for w in word))
                        assert gap(a,b,length,capacity,rise,fall)==want
                        for loss in range(max(0,a-b),capacity+1):
                            assert fall_fits(a,b,length,capacity,rise,fall,loss)==(loss<=want[2])
                        count += 1
    return count


def check_retention():
    rng = Random(78039)
    checked = 0
    for _ in range(360):
        capacity = rng.randrange(1,8)
        rise = rng.randrange(capacity+1)
        fall = rng.randrange(capacity+1)
        word = [rng.randrange(capacity+1)]
        for t in range(rng.randrange(1,10)):
            word.append(rng.randrange(max(0,word[-1]-fall),min(capacity,word[-1]+rise)+1))
        n = len(word)
        samples = [(t,v) for t,v in enumerate(word) if t in (0,n-1) or rng.randrange(2)]
        candidates = []
        for k in range(len(samples)-1):
            for idx in combinations(range(1,len(samples)-1),k):
                pins = dict(samples[i] for i in (0,*idx,len(samples)-1))
                low,high = envelopes(capacity,[rise]*(n-1),[fall]*(n-1),pins)
                got = linear_bound(low,high,[fall]*(n-1))[0]
                candidates.append((got,len(pins)))
        for limit in range(capacity+1):
            count = min((size for worst,size in candidates if worst<=limit),default=None)
            assert count==choose(samples,capacity,rise,fall,limit)
            checked += 1
    return checked


if __name__ == '__main__':
    print(check_all_gaps(),"constant-rate gap classes")
    print(check_retention(),"retention budgets independently checked")
