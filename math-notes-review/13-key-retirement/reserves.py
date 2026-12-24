"""Protected capacity for one-time replacement windows. Only integer counts.

Dates are inclusive, numbered from 1. Each jobs triple is (release, deadline,
number of records). No input keys, payloads or credentials.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class Certificate:
    fixed: tuple           # Protected units to make available at each date
    fixed_cuts: tuple      # Disjoint triples (a, b, deficit)
    elastic: int           # Movable, on-demand units required over all dates
    elastic_cuts: tuple    # Disjoint quadruples (a, b, deficit, lost dates)

    @property
    def losses(self):
        return tuple(sorted(t for _, _, _, dates in self.elastic_cuts for t in dates))


def reserve(cap, jobs, f):
    """Exact optima with matching witnesses. Additional service is protected."""
    cap, jobs = tuple(cap), tuple(jobs)
    n = len(cap)
    if not n or any(type(x) is not int or x < 0 for x in (*cap, f)):
        raise ValueError("nonnegative integer capacity, f and a nonempty horizon required")
    if any(any(type(t) is not int for t in (r, d, q)) or
           not (1 <= r <= d <= n and q >= 0) for r, d, q in jobs):
        raise ValueError("invalid (release, deadline, count)")
    f = min(f, n)
    # counts[r] accumulates demand released at r with deadline <= b
    counts = [0] * (n+1)
    by_due = [[] for _ in counts]
    for r, d, q in jobs:
        by_due[d].append((r, q))
    fixed = [0] * (n+1)
    elastic = [[0]*(f+1) for _ in counts]
    s_back = [None for _ in counts]
    a_back = [[None]*(f+1) for _ in counts]
    for b in range(1, n+1):
        for r, q in by_due[b]:
            counts[r] += q
        fixed[b] = fixed[b-1]
        elastic[b] = elastic[b-1].copy()
        gap, largest = 0, []
        for a in range(b, 0, -1):
            gap += counts[a] - cap[a-1]
            if cap[a-1]:
                largest.append((cap[a-1], a))
                largest.sort(reverse=True)
                del largest[f:]
            for h in range(len(largest)+1):
                if h:
                    gap_loss += largest[h-1][0]
                else:
                    gap_loss = gap
                if gap_loss <= 0:
                    continue
                if h == len(largest) and fixed[a-1] + gap_loss > fixed[b]:
                    fixed[b] = fixed[a-1] + gap_loss
                    s_back[b] = (a, b, gap_loss)
                for g in range(h, f+1):
                    val = elastic[a-1][g-h] + gap_loss
                    if val > elastic[b][g]:
                        elastic[b][g] = val
                        a_back[b][g] = (a, b, gap_loss, h)
    s_wit, a_wit = [], []
    t = n
    while t:
        if s_back[t]:
            s_wit.append(s_back[t])
            t = s_back[t][0]-1
        else:
            t -= 1
    t, g = n, f
    while t:
        if a_back[t][g]:
            a, b, z, h = a_back[t][g]
            dates = sorted(range(a,b+1), key=lambda i: (cap[i-1],i), reverse=True)
            a_wit.append((a,b,z,tuple(dates[:h])))
            t, g = a-1, g-h
        else:
            t -= 1
    moves = tuple(y-x for x,y in zip(fixed,fixed[1:]))
    return Certificate(moves, tuple(reversed(s_wit)), elastic[n][f], tuple(reversed(a_wit)))


def rescue(available, jobs):
    """Earliest deadline first. Return emergency commits by date.

    available contains realized normal service counts, possibly with a
    prearranged protected calendar added. Jobs use reserve() conventions.
    """
    from heapq import heappush, heappop
    future, heap, extra = iter(sorted(jobs)), [], []
    pending = next(future, None)
    for t, room in enumerate(available, 1):
        while pending and pending[0] == t:
            heappush(heap, pending[1:])
            pending = next(future, None)
        while room and heap:
            due, q = heappop(heap)
            served = min(room, q)
            room -= served
            if q > served:
                heappush(heap, (due, q-served))
        now = 0
        while heap and heap[0][0] == t:
            now += heappop(heap)[1]
        extra.append(now)
    if pending or heap:
        raise ValueError("job outside calendar")
    return tuple(extra)


EXAMPLE = [(1,2,384), (3,4,416), (5,6,480), (7,8,352), (2,5,64), (4,8,96)]

if __name__ == "__main__":
    for f in range(5):
        plan = reserve([256]*8, EXAMPLE, f)
        print(f, sum(plan.fixed), plan)
