"""Minimum-sized disjoint digest cover for a menu of batch caps, Python 3.11+."""
from dataclasses import dataclass
import argparse
import json
from pathlib import Path


def height(n):
    return (n-1).bit_length()


def excess(n,t):
    return 0 if n <= 1 << t else ((n-1) >> (t+1))+1


def branches(n):
    """Expose one more imperfect split at a time along the rightmost chain."""
    perfect = []
    while n & (n-1):
        yield tuple(perfect), n
        w = 1 << (n.bit_length()-1)
        perfect.append(w)
        n -= w
    yield tuple(perfect+[n]), 0


@dataclass(frozen=True)
class Layout:
    perfect: tuple
    tail: int
    splits: tuple

    @property
    def slots(self):
        return len(self.perfect)+int(bool(self.tail))+sum(self.splits)

    @property
    def n(self):
        return sum(self.perfect)+self.tail

    def offsets(self):
        return tuple(sum(w >> (t+1) for w in self.perfect)
                     + excess(self.tail,t)-r for t,r in enumerate(self.splits))+(0,)

    def worst(self,k,mode='upto'):
        if type(k) is not int or not 1 <= k <= self.n or mode not in ('exact','upto'):
            raise ValueError('invalid batch size or mode')
        best = min((k*t+x,t) for t,x in enumerate(self.offsets()))
        return best if mode=='upto' else min(best,(self.n-k,-1))

    def widths(self):
        """Expand only if O(slots) output is appropriate."""
        remain = list(self.splits)
        def visit(w):
            t = w.bit_length()-2
            if w>1 and remain[t]:
                remain[t]-=1
                yield from visit(w//2)
                yield from visit(w//2)
            else:
                yield w
        for w in self.perfect:
            yield from visit(w)
        if self.tail:
            yield self.tail
        if any(remain):
            raise ArithmeticError('infeasible split vector')


def minimize(table, key, entry):
    if key not in table or entry < table[key]:
        table[key] = entry


def branch_solution(n, requests, perfect, tail):
    h, p = height(n), len(requests)
    # At a level, rows[i] maps the least required splits to
    # (cost charged at smaller thresholds, finalized split counts).
    active = {(0,0):(0,())}
    for t in range(h):
        available = sum(w >> (t+1) for w in perfect)
        roots = perfect.count(1 << (t+1))
        offset = available + excess(tail,t)
        rows = [{} for _ in range(p+1)]
        for (i,r),state in active.items():
            rows[i][r] = state
        active = {}
        for i,row in enumerate(rows):
            for r,(cost,path) in row.items():
                # Advance to the parent height and close this level.
                parent = max(0,(r-roots+1)//2)
                minimize(active, (i,parent), (cost+r,path+(r,)))
                # Or assign the next contract here.
                if i < p:
                    k,b = requests[i]
                    need = max(r,k*t+offset-b)
                    if need <= available:
                        minimize(rows[i+1], need, (cost,path))
        if not active:
            return None
    if (p,0) not in active:
        return None
    return Layout(perfect,tail,active[p,0][1])


def solve(n,menu):
    if type(n) is not int or n<1:
        raise ValueError('expected a positive number of records')
    req = []
    for k,b,mode in menu:
        if (type(k) is not int or type(b) is not int or not 1<=k<=n
                or b<0 or mode not in ('upto','exact')):
            raise ValueError('expected [size, nonnegative digest cap, exact or upto]')
        if b>=k*height(n) or (mode=='exact' and b>=n-k):
            continue
        req.append((k,b))
    req.sort(reverse=True)
    winner = None
    for perfect,tail in branches(n):
        plan = branch_solution(n,req,perfect,tail)
        if plan is not None and (winner is None or plan.slots < winner.slots):
            winner = plan
    if winner is None:
        raise ArithmeticError('a complete singleton cache should always suffice')
    return winner


def output(n,menu,expand=False):
    best = solve(n,menu)
    individual = [solve(n,[r]).slots for r in menu]
    details = []
    for r,s in zip(menu,individual):
        k,b,mode = r
        peak,t = best.worst(k,mode)
        if peak>b:
            raise ArithmeticError('cap was not met')
        details.append(dict(size=k, cap=b, mode=mode, peak=peak, threshold=t, alone=s))
    answer = dict(records=n, slots=best.slots, digest_bytes_at_32=32*best.slots,
                  largest_individual=max(individual,default=1), perfect=best.perfect,
                  unsplit_tail=best.tail, splits=best.splits, guarantees=details)
    if expand:
        if best.slots > 65536:
            raise ValueError('explicit widths limited to 65536 cache slots')
        answer['widths'] = list(best.widths())
    return answer


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config',type=Path)
    parser.add_argument('--expand',action='store_true')
    args = parser.parse_args()
    try:
        obj = json.loads(args.config.read_text())
        if set(obj) != {'records','menu'}:
            raise ValueError('use records and menu only')
        print(json.dumps(output(obj['records'],obj['menu'],args.expand),indent=2))
    except (ValueError,TypeError) as err:
        parser.error(str(err))
