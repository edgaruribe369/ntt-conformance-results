# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run with python -B check.py."""
from itertools import combinations_with_replacement, product
import random
from study import Bin, bins, distance, read, replay, streams, date, DAY
from sensitivity import analyse
from test_audit import main as check_windows


def enumerate_ticks(chains, b):
    # Independent discrete schedules at 0,1,2. Do not rely on rate-table indexing.
    sizes = [len(chain)-1 for chain in chains]
    values = []
    for times in product(*(combinations_with_replacement(range(3), n) for n in sizes)):
        area = 0
        for t in (0, 1):
            states = [chain[sum(u <= t for u in ts)][2] for chain, ts in zip(chains, times)]
            area += distance(states)
        values.append((sum(times, ()), area))
    for flags, width in enumerate(b.widths()):
        def project(times):
            return tuple(v for j, v in enumerate(times) if (flags >> j) & 1)
        cells = {}
        for ts, area in values:
            cells.setdefault(project(ts), []).append(area)
        assert max(max(x)-min(x) for x in cells.values()) == width
        actual = cells[project([x[0] for x in b.events])]
        assert (min(actual), max(actual)) == b.known(flags)


def grid_checks():
    rng = random.Random(12232026)
    total = 0
    for _ in range(300):
        chains = []
        for j in range(rng.choice((2, 3))):
            state = rng.randrange(8)
            chain = [(0, 'start', state)]
            for i, t in enumerate(sorted(rng.randrange(3) for _ in range(rng.randrange(3)))):
                state ^= rng.randrange(1, 8)
                chain.append((t, str((j, i)), state))
            chains.append(chain)
        b = Bin(0, 2, chains)
        enumerate_ticks(chains, b)
        total += 1 << b.size
    return total


def check_archive():
    raw = read('sets')
    assert len(raw['der']) == len(set(raw['der'])) == 166
    assert len(raw['masks']) == 37
    rows = read('node')['rows']
    assert len({r['id'] for r in rows}) == len({r['tag'] for r in rows}) == len(rows) == 92
    assert {r['tag'] for r in rows if r['changelog'] != r['at'][:10]} == {
        'v20.11.0', 'v22.17.0', 'v24.15.0'}
    for r in read('python'):
        assert r['publisher_commit'] == r['tag_commit']
        assert r['tag_commit_time'][:10] == r['date']
    for r in rows + read('python') + read('source'):
        mask = int(raw['masks'][r['bundle_sha256']], 16)
        assert mask.bit_length() <= len(raw['der']) and mask.bit_count() == r['count']
    full = replay()
    assert full == read('results')
    assert sum(x['area'] for x in full['node_pairs'].values()) == 555477496
    assert full['python_source']['area'] == 187111408
    assert full['node_month']['budget'] == {'50': 4, '90': 15, '100': 23}
    s = analyse()
    assert s == read('sensitivity')
    assert s['by_clock']['RR'] == {'min': 4392*DAY, 'max': 4519*DAY}
    assert s['by_clock']['SS']['min'] == full['python_source']['area']
    node, _, py, _ = streams()
    for name, dataset in [('node', node), ('python', py)]:
        for kind in ('day', 'week', 'month', 'quarter'):
            v = full[name+'_'+kind]
            groups = list(bins(dataset, kind))
            tables = [b.widths() for b in groups]
            assert v['optimal'][0]['width'] == v['maximum']-v['minimum']
            assert v['optimal'][-1]['width'] == 0
            last = v['optimal'][0]['width']
            for k, r in enumerate(v['optimal']):
                chosen = set(r['selected'])
                assert len(chosen) == k
                w = 0
                for b, table in zip(groups, tables):
                    m = sum(1 << j for j, e in enumerate(b.events) if e[1] in chosen)
                    w += table[m]
                assert w == r['width'] <= min(last, v['largest'][k], v['greedy'][k])
                last = w
                if name == 'node':
                    a, z = r['conditional']
                    assert a <= 555477496 <= z and z-a <= w
    march = next(b for b in bins(node, 'month') if str(date(b.a)) == '2026-03-01')
    assert march.widths() == [12*31*DAY]*3+[0]
    assert sum(len(v[0]) for v in py.values()) == 35


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    check_archive()
    print('Checked archive, witnesses, optimal selections and sensitivity')
    print('Checked', grid_checks(), 'query subsets across 300 random bins')
    assert check_windows() == read('audit_checks')
    print('Window tests passed')
