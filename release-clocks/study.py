# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline replay. Times in UTC seconds. Python 3.10+."""
from datetime import datetime, timezone
from itertools import combinations, product, pairwise
import json
from inventory import read

DAY = 86400


def epoch(s):
    return int(datetime.fromisoformat(s.removesuffix("Z")).replace(tzinfo=timezone.utc).timestamp())


def date(t):
    return datetime.fromtimestamp(t, timezone.utc).date()


def distance(values):
    return sum((a ^ b).bit_count() for a, b in combinations(values, 2))


class Bin:
    """Chains start with (time, label, mask) for the fixed opening inventory."""
    def __init__(self, a, b, chains):
        self.a, self.b = a, b
        self.events = []
        factors = []
        for chain in chains:
            prev = chain[0][2]
            seq = [(0, prev)]
            for t, name, value in chain[1:]:
                if value == prev:
                    continue
                flag = 1 << len(self.events)
                self.events.append((t, name, (prev ^ value).bit_count()))
                seq.append((flag | seq[-1][0], value))
                prev = value
            factors.append(seq)
        self.rate = {sum(key): distance(values) for key, values in
                     (zip(*items) for items in product(*factors))}
        self.size = len(self.events)
        self.full = (1 << self.size)-1

    def widths(self):
        # Subset maximum transform indexed by positions allowed to differ.
        d = [0]*(self.full+1)
        for (x, u), (y, v) in combinations(self.rate.items(), 2):
            d[x ^ y] = max(d[x ^ y], abs(u-v))
        for i in range(self.size):
            bit = 1 << i
            for m in range(self.full+1):
                if m & bit:
                    d[m] = max(d[m], d[m ^ bit])
        return [d[self.full ^ m]*(self.b-self.a) for m in range(self.full+1)]

    def known(self, chosen):
        # Min/max areas given the actual values of the selected timestamps.
        fixed = {i: e[0] for i, e in enumerate(self.events) if (chosen >> i) & 1}
        layer = {0: (0, 0)}
        for l, r in pairwise(sorted({self.a, self.b, *fixed.values()})):
            target = sum(1 << i for i, t in fixed.items() if t <= l)
            nxt = {}
            for x, v in self.rate.items():
                if (x & chosen) != target:
                    continue
                choices = [uv for y, uv in layer.items() if (x & y) == y]
                if choices:
                    inc = v*(r-l)
                    nxt[x] = (min(z[0] for z in choices)+inc, max(z[1] for z in choices)+inc)
            layer = nxt
        return min(v[0] for v in layer.values()), max(v[1] for v in layer.values())


def bins(streams, kind):
    cuts = {t for seq, end in streams.values() for t in (seq[0][0], end)}
    lo, hi = min(cuts), max(cuts)
    for t in range((lo//DAY+1)*DAY, hi, DAY):
        d = date(t)
        if (kind == 'day' or kind == 'week' and not d.weekday() or
                d.day == 1 and (kind == 'month' or kind == 'quarter' and d.month % 3 == 1)):
            cuts.add(t)
    for a, b in pairwise(sorted(cuts)):
        factors = []
        for seq, end in streams.values():
            if seq[0][0] <= a < end:
                initial = [seq[0]]+[e for e in seq[1:] if e[0] < a]
                factors.append(initial[-1:]+[e for e in seq[1:] if a <= e[0] < b])
        if factors:
            yield Bin(a, b, factors)


def frontier(parts, reveal):
    dp = [(0, ())]
    widths = [part.widths() for part in parts]
    first = last = low = high = 0
    pool = []
    for i, (p, ws) in enumerate(zip(parts, widths)):
        length = p.b-p.a
        first += p.rate[p.full]*length
        last += p.rate[0]*length
        low += min(p.rate.values())*length
        high += max(p.rate.values())*length
        opts = [min((w, mask) for mask, w in enumerate(ws) if mask.bit_count() == k)
                for k in range(p.size+1)]
        for j, (_, name, size) in enumerate(p.events):
            pool.append((-size, name, i, 1 << j))
        new = [None]*(len(dp)+p.size)
        for k, (old, positions) in enumerate(dp):
            for j, (w, mask) in enumerate(opts):
                cand = old+w, positions+(mask,)
                if new[k+j] is None or new[k+j] > cand:
                    new[k+j] = cand
        dp = new

    def heuristic(greedy):
        remaining = sorted(pool)
        values = [high-low]
        masks = [0]*len(parts)
        def gain(item):
            _, _, i, flag = item
            return widths[i][masks[i]]-widths[i][masks[i] | flag]
        while remaining:
            item = max(remaining, key=gain) if greedy else remaining[0]
            values.append(values[-1]-gain(item))
            remaining.remove(item)
            masks[item[2]] |= item[3]
        return values

    rows = []
    for w, masks in dp:
        picked = [e[1] for p, m in zip(parts, masks) for j, e in enumerate(p.events)
                  if m & (1 << j)]
        row = dict(width=w, selected=picked)
        if reveal:
            row['conditional'] = [sum(q) for q in zip(*(p.known(m) for p, m in zip(parts, masks)))]
        rows.append(row)
    target = {str(x): next(k for k, (w, _) in enumerate(dp) if 100*w <= (100-x)*(high-low))
              for x in [50, 90, 100]}
    return dict(bins=len(parts), effective=len(pool), max_bin=max(p.size for p in parts),
                opening=first, closing=last, minimum=low, maximum=high, budget=target,
                largest=heuristic(False), greedy=heuristic(True), optimal=rows)


def streams():
    masks = {key: int(x, 16) for key, x in read('sets')['masks'].items()}
    node, py, src = read('node'), read('python'), read('source')
    n0, p0, end = map(epoch, ('2023-11-01', '2025-01-27', '2026-12-22'))

    def build(rows, key, label, start, stop=end):
        seq = sorted((epoch(r[key]), r[label], masks[r['bundle_sha256']]) for r in rows)
        assert sum(t <= start for t, _, _ in seq) <= 1 and seq[-1][0] < stop
        return [(max(t, start), name, value) for t, name, value in seq], stop

    def lines(key):
        return {v: build([r for r in node['rows'] if r['tag'].startswith('v'+v+'.')],
                         key, 'tag', n0, min(epoch(s['end']), end)) for v, s in node['schedule'].items()}

    python = {p: build([r for r in py if r['project'] == p], 'date', 'wheel', p0)
              for p in ('certifi', 'pip')}
    source = {p: build([r for r in src if r['source'] == p], 'date', 'commit', n0 if p == 'node' else p0)
              for p in ('certifi', 'pip', 'node')}
    return lines('at'), lines('changelog'), python, source


def intersect(a, b):
    total = changed = area = peak = 0
    def spans(stream):
        seq, end = stream
        return [(t, u, x) for (t, _, x), (u, _, _) in pairwise(seq+[(end, '', 0)])]
    for (s, t, x), (u, v, y) in product(spans(a), spans(b)):
        dt = min(t, v)-max(s, u)
        if dt > 0:
            size = (x ^ y).bit_count()
            total += dt
            changed += dt*bool(size)
            area += dt*size
            peak = max(peak, size)
    return dict(seconds=total, unequal=changed, area=area, peak=peak)


def replay():
    node, dates, py, src = streams()
    out = {'python_source': intersect(src['certifi'], src['pip'])}
    for name, s in [('node', node), ('changelog', dates)]:
        out[name+'_pairs'] = {a+'-'+b: intersect(s[a], s[b]) for a, b in combinations(s, 2)}
        out[name+'_vs_main'] = {a: intersect(s[a], src['node']) for a in s}
    for name, s in [('node', node), ('python', py)]:
        for kind in ('day', 'week', 'month', 'quarter'):
            out[name+'_'+kind] = frontier(list(bins(s, kind)), name == 'node')
    return out


if __name__ == '__main__':
    print(json.dumps(replay(), separators=(',', ':'), sort_keys=True))
