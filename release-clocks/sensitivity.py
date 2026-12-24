# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Vary release windows, keep the source clock fixed. No network access."""
import json
from audit import audit
from study import streams, DAY, intersect


def analyse():
    _, _, releases, source = streams()
    keys = ('certifi', 'pip')
    start, end = releases['pip'][0][0][0], releases['pip'][1]
    target = intersect(*(source[k] for k in keys))['area']

    def bound(flags, delta=0, witness=False):
        tracks, sides = [], []
        for k, flag in zip(keys, flags):
            seq = (releases if flag else source)[k][0]
            tracks.append(seq)
            sides.append((seq[0][2], [(max(start, t-delta), min(end, t+DAY+delta), x)
                                      if flag else (t, t, x) for t, _, x in seq[1:]]))
        a = audit(*sides, start, end)
        record = {'min': a['min'], 'max': a['max']}
        for mode in ('min', 'max'):
            histories = []
            for old, times, (_, windows) in zip(tracks, a[mode+'_times'], sides):
                assert len(times) == len(windows) and times == sorted(times)
                assert all(l <= t <= r for t, (l, r, _) in zip(times, windows))
                histories.append(([(t, name, x) for t, (_, name, x)
                                   in zip([start]+times, old)], end))
            assert intersect(*histories)['area'] == a[mode]
            if witness:
                record[mode+'_times'] = a[mode+'_times']
        return record

    # Nested intervals. For the given archive the first crossing lies within 30 days.
    def first(multiplier):
        l, r = 0, 30*DAY
        def above(x):
            return bound((1, 1), x)['min'] > multiplier*target
        assert above(l) and not above(r)
        while r-l > 1:
            m = (l+r)//2
            if above(m):
                l = m
            else:
                r = m
        return dict(seconds=r, before=bound((1, 1), l), at=bound((1, 1), r, True))

    return dict(by_clock={a+b: bound((a == 'R', b == 'R')) for a in 'SR' for b in 'SR'},
                expansion={str(d): bound((1, 1), d*DAY) for d in (0, 1, 3, 7, 14)},
                twice=first(2), equal=first(1))


if __name__ == '__main__':
    print(json.dumps(analyse(), indent=2))
