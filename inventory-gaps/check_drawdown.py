"""Independent sharp drawdown test via enumerating bounded integer time histories."""
# SPDX-License-Identifier: MIT
from collections import defaultdict
from itertools import accumulate
from random import Random


def envelopes(capacity, upward, downward, pins):
    """Project the feasible path set onto its lowest and highest trajectories."""
    n = len(upward) + 1
    assert len(downward) + 1 == n
    low = [0] * n
    high = [capacity] * n
    for i, value in pins.items():
        low[i] = high[i] = value
    for step, (rise, fall) in enumerate(zip(upward, downward, strict=True)):
        i = step + 1
        high[i] = min(high[i], high[i-1] + rise)
        low[i] = max(low[i], low[i-1] - fall)
    for i in range(n-2, -1, -1):
        high[i] = min(high[i], high[i+1] + downward[i])
        low[i] = max(low[i], low[i+1] - upward[i])
    if any(a > b for a, b in zip(low,high,strict=True)):
        return None
    return low, high


def linear_bound(low, high, downward):
    """Return exact maximum drop and one tight index pair."""
    down = tuple(accumulate(downward, initial=0))
    cut = 0
    peak = None
    result = (0,0,0)
    for j, floor in enumerate(low):
        barrier = floor + down[j]
        while cut <= j and high[cut] + down[cut] < barrier:
            if peak is None or high[cut] > high[peak]:
                peak = cut
            cut += 1
        if peak is not None:
            result = max(result, (high[peak] - floor, peak, j))
        if cut <= j:
            result = max(result, (down[j] - down[cut], cut, j))
    return result


def anchored_minimum(pins):
    """Realized minimum equals observed ordered drop."""
    peak = 0
    observed = 0
    for _, value in sorted(pins.items()):
        peak = max(peak, value)
        observed = max(observed, peak-value)
    return observed


def paths(capacity, upward, downward):
    def extend(path):
        if len(path) == len(upward)+1:
            yield path
            return
        i = len(path)-1
        for val in range(max(0,path[-1]-downward[i]),
                         min(capacity,path[-1]+upward[i])+1):
            yield from extend(path+(val,))
    for start in range(capacity+1):
        yield from extend((start,))


def largest_loss(history):
    peak = 0
    drop = 0
    for value in history:
        peak = max(peak,value)
        drop = max(drop,peak-value)
    return drop


def compare(capacity, upward, downward, selected):
    n = len(upward)+1
    classes = defaultdict(list)
    for h in paths(capacity,upward,downward):
        classes[tuple(h[i] for i in selected)].append(h)
    cases = 0
    for values, histories in classes.items():
        pins = dict(zip(selected,values,strict=True))
        low, high = envelopes(capacity,upward,downward,pins)
        for i, column in enumerate(zip(*histories,strict=True)):
            assert low[i] == min(column) and high[i] == max(column)
        down = tuple(accumulate(downward, initial=0))
        for j in range(n):
            for i in range(j+1):
                expected = min(high[i]-low[j],down[j]-down[i])
                assert expected == max(h[i]-h[j] for h in histories)
        bounds = [largest_loss(h) for h in histories]
        upper,index_i,index_j = linear_bound(low,high,downward)
        assert upper == max(bounds)
        assert any(h[index_i]-h[index_j] == upper for h in histories)
        assert anchored_minimum(pins) == min(bounds)
        cases += 1
    return cases


def run():
    rng = Random(381242)
    count = 0
    for _ in range(450):
        cap = rng.randrange(1,6)
        n = rng.randrange(1,7)
        upward = [rng.randrange(cap+1) for i in range(n-1)]
        downward = [rng.randrange(cap+1) for i in range(n-1)]
        selected = [i for i in range(n) if rng.randrange(2)]
        count += compare(cap,upward,downward,selected)
    print(f"{count} observation classes, each tested against all compatible histories")


if __name__ == '__main__':
    run()
