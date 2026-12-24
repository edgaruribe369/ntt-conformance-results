"""Exact finite quorum calculations using rational arithmetic, Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod
from functools import lru_cache


def payoff(n, r, k=None):
    """Lookup table by number of flagged sites. k live needed out of r."""
    k = r // 2 + 1 if k is None else k
    if not 1 <= k <= r <= n:
        raise ValueError("require 1 <= k <= r <= n")
    return tuple(Q(sum(comb(x, j) * comb(n-x, r-j) for j in range(r-k+1, r+1)),
                   comb(n, r)) for x in range(n+1))


def dot(f, p):
    if len(f) != len(p):
        raise ValueError("size mismatch")
    return sum(a*b for a, b in zip(f, p))


def weights(nodes):
    """Signed integer multiple of the divided-difference stencil."""
    return tuple((-1)**i * prod(b-a for a, b in
                 combinations(nodes[:i]+nodes[i+1:], 2)) for i in range(len(nodes)))


def split(n, nodes):
    """Extract the two probability laws witnessing one circuit."""
    v = weights(nodes)
    mass = sum(w for w in v if w > 0)
    return tuple(tuple(Q(max(0, sign*(v[nodes.index(x)] if x in nodes else 0)), mass)
                       for x in range(n+1)) for sign in [1, -1])


def degrees(size, allowed=(1, 2)):
    # degree zero only for singleton bins. All designs preserve the fleet mean.
    if size == 1:
        return (0,)
    return tuple(d for d in allowed if 1 <= d < size)


def valid(layout, n):
    start = 0
    for a, b, d in layout:
        if a != start or b < a or d not in degrees(b-a+1):
            raise ValueError("invalid range or degree")
        start = b+1
    if start != n+1:
        raise ValueError("layout must cover 0 through n")


def summary(layout, p):
    valid(layout, len(p)-1)
    if sum(p) != 1 or min(p) < 0:
        raise ValueError("not a probability law")
    return tuple(tuple(sum(comb(x,j)*p[x] for x in range(a,b+1))
                       for j in range(d+1)) for a,b,d in layout)


def solve(nodes, moments):
    """Lagrange inversion. Input binomial moments, output local masses."""
    m = moments[0]
    if len(nodes) == 1:
        return (m,)
    u = moments[1]
    if len(nodes) == 2:
        a, b = nodes
        x = Q(b*m-u, b-a)
        return (x, m-x)
    v = 2*moments[2]+u
    result = []
    for i, x in enumerate(nodes):
        a, b = nodes[:i]+nodes[i+1:]
        result.append(Q(v-(a+b)*u+a*b*m, (x-a)*(x-b)))
    return tuple(result)


def bounds(f, layout, observations):
    """Sharp posterior endpoints with sparse attaining laws for exact counters."""
    n = len(f)-1
    valid(layout, n)
    if len(observations) != len(layout) or sum(m[0] for m in observations) != 1:
        raise ValueError("invalid masses")
    laws = [[Q(0)]*(n+1) for _ in range(2)]
    for (a,b,d), m in zip(layout, observations):
        if len(m) != d+1:
            raise ValueError("invalid moment count")
        low = high = None
        for nodes in combinations(range(a,b+1), d+1):
            p = solve(nodes, m)
            if min(p) < 0:
                continue
            v = sum(f[x]*w for x,w in zip(nodes,p))
            if low is None or v < low[0]:
                low = (v, nodes, p)
            if high is None or v > high[0]:
                high = (v, nodes, p)
        if low is None:
            raise ValueError("infeasible counters")
        for law, (_, nodes, p) in zip(laws, [low, high]):
            for x,w in zip(nodes,p):
                law[x] = w
    return tuple((dot(f,p), tuple(p)) for p in laws)


def circuits(n, workload, a, b, d):
    for nodes in combinations(range(a, b+1), d+2):
        w = weights(nodes)
        z = sum(w[::2])
        y = sum(t*s for t,s in zip(nodes[::2],w[::2]))
        for i, f in enumerate(workload):
            h = abs(sum(t*f[x] for x,t in zip(nodes,w)))
            yield (Q(y,z), h/z, h/y, i, nodes)


def envelope(f, layout):
    """Vertices of the attainable upper boundary at exact common mean."""
    n = len(f)-1
    valid(layout, n)
    best = {Q(0): (Q(0), (0,)), Q(n): (Q(0), (n,))}
    for a,b,d in layout:
        for mean, gap, _, _, nodes in circuits(n, [f], a, b, d):
            if mean not in best or gap > best[mean][0]:
                best[mean] = (gap, nodes)
    hull = []
    for x, (y, nodes) in sorted(best.items()):
        while len(hull) >= 2:
            a, p, _ = hull[-2]
            b, q, _ = hull[-1]
            if (q-p)*(x-b) > (y-q)*(b-a):
                break
            hull.pop()
        hull.append((x,y,nodes))
    return tuple(hull)


def at(hull, mean):
    for (a,x,_), (b,y,_) in zip(hull, hull[1:]):
        if a <= mean <= b:
            return ((b-mean)*x+(mean-a)*y)/(b-a)
    raise ValueError("mean outside fleet")


@lru_cache(maxsize=8)
def costs(workload):
    """Record the largest score, query index and witness for every local bin."""
    n = len(workload[0])-1
    if n < 1 or any(len(f)!=n+1 for f in workload):
        raise ValueError("incompatible queries")
    zero = (Q(0), -1, ())
    tables = [{(x,x,0): zero for x in range(n+1)} for _ in range(2)]
    for d in (1,2):
        for _,gap,rare,i,nodes in circuits(n, workload, 0, n, d):
            key = (nodes[0], nodes[-1], d)
            for t,value in zip(tables, [rare,gap]):
                t[key] = max(t.get(key,zero), (value,i,nodes))
        for length in range(d+1,n+2):
            for a in range(n+2-length):
                b = a+length-1
                for t in tables:
                    key = (a,b,d)
                    t[key] = max(t.get(k,zero) for k in
                                 (key,(a+1,b,d),(a,b-1,d)))
    return tuple(tables)


def optimize(workload, budget, rare=True, allowed=(1,2)):
    """Minimum worst width per unit mean (or unrestricted width) over layouts."""
    n = len(workload[0])-1
    loss = costs(workload)[0 if rare else 1]

    @lru_cache(None)
    def best(t, available):
        if not t:
            return (Q(0), ())
        ans = None
        for a in range(t):
            for d in degrees(t-a, allowed):
                if available < d+1:
                    continue
                prefix = best(a, available-d-1)
                if prefix is not None:
                    key = (a,t-1,d)
                    candidate = (max(prefix[0],loss[key][0]), prefix[1]+(key,))
                    if ans is None or candidate < ans:
                        ans = candidate
        return ans

    ans = best(n+1, budget)
    if ans is None:
        raise ValueError("insufficient budget")
    return ans


def erased(interval, eta):
    lo,hi = interval
    if not 0 <= eta <= 1 or not 0 <= lo <= hi <= 1:
        raise ValueError("invalid missing mass or endpoints")
    return (lo*(1-eta), hi*(1-eta)+eta)


def split_loss(reported, lost, eta, mean):
    """Worst width for known overall mean and known missing fraction.

    Each hull consists of triples returned by envelope(). A separate total
    count is assumed to survive. Returns width and the share of the
    unconditional mean allocated to missing observations.
    """
    n = reported[-1][0]
    if n != lost[-1][0] or not 0 <= eta <= 1 or not 0 <= mean <= n:
        raise ValueError("incompatible profiles, missing fraction or mean")
    if eta == 0:
        return at(reported,mean),Q(0)
    if eta == 1:
        return at(lost,mean),mean
    candidates = {eta*x for x,_,_ in lost}
    candidates.update(mean-(1-eta)*x for x,_,_ in reported)
    return max(((1-eta)*at(reported,(mean-z)/(1-eta))+eta*at(lost,z/eta),z)
               for z in candidates if 0 <= z <= eta*n and 0 <= mean-z <= (1-eta)*n)


def monotone_loss(n, nodes, step):
    """Circuit gap over all monotone unit-range tables with bounded increments."""
    if not 0 <= step <= 1:
        raise ValueError("step cap must be in [0,1]")
    p,q = split(n,nodes)
    tails = [sum(p[i:])-sum(q[i:]) for i in range(1,n+1)]
    def orient(sign):
        total, left = Q(0), Q(1)
        for advantage in sorted((sign*t for t in tails),reverse=True):
            if advantage<=0 or not left:
                break
            amount = min(left,step)
            total += advantage*amount
            left -= amount
        return total
    return max(orient(1),orient(-1))
