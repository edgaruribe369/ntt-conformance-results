"""Minimize the total for all width-k windows under an arbitrary-subset cap."""
from functools import cache
from planner import height, left, curve
from study import N, table


def options(n,m,k,cap,limit=None):
    if not (1 <= m <= n and 1 <= k <= n and cap >= 0):
        raise ValueError('invalid sizing')
    def hits(i,w):
        # Start of a valid window that intersects this block.
        return min(n-k,i+w-1) - max(0,i-k+1) + 1

    @cache
    def traffic(i,w):
        if w == 1:
            return 0
        a = left(w)
        return (2*hits(i,w)-hits(i,a)-hits(i+a,w-a)
                + traffic(i,a)+traffic(i+a,w-a))

    for t in range(min(height(n),cap//k)+1):
        @cache
        def solve(i,w,r):
            """For r slots map nondominated excesses to (total, widths)."""
            if r == 1:
                if limit is not None and height(w) > limit:
                    return {}
                z = max(x-u*t for u,x in enumerate(curve((w,))))
                return {} if z > cap-t*k else {z:(traffic(i,w),(w,))}
            a = left(w)
            results = {}
            for j in range(max(1,r-w+a),min(r,a+1)):
                for u,(x,sizes) in solve(i,a,j).items():
                    for v,(y,rest) in solve(i+a,w-a,r-j).items():
                        if u+v <= cap-t*k:
                            cost = x+y
                            if u+v not in results or cost < results[u+v][0]:
                                results[u+v] = cost, sizes+rest
            kept = {}
            low = None
            for charge in sorted(results):
                if low is None or results[charge][0] < low:
                    kept[charge] = results[charge]
                    low = results[charge][0]
            return kept
        for z,(value,widths) in solve(0,n,m).items():
            yield k*t+z, value, widths
        solve.cache_clear()


def points(limit=None):
    n,m,k = N,64,64
    frontier = sorted(options(n,m,k,175,limit))
    rows = []
    for bound in range(144,176):
        choices = [(v,w) for c,v,w in frontier if c <= bound]
        if not choices:
            continue
        cost,w = min(choices)
        profile = curve(w)
        assert max(profile[:k+1]) <= bound
        rows.append((limit or 9,bound,cost,profile[1],max(profile[:k+1]),' '.join(map(str,w))))
    return rows


def export():
    return table([('limit','allowance','window_total','singleton','attained_peak','lengths'),*points(),*points(4)])


if __name__ == '__main__':
    print(export(),end='')
