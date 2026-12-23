# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Integer bounds for an anonymous chain of adjacent ordinal score counts.

tables[i] contains triples (score_i, score_next, positive_integer_count).
A record passes every version when its minimum score reaches the cutoff.
"""
from collections import Counter, defaultdict, deque

_S = "source"
_T = "sink"


def _threshold(value):
    if type(value) is not int:
        raise ValueError("Expected an integer cutoff")


def _layers(tables):
    layers, edges = [], []
    for table in tables:
        left, right, cells = Counter(), Counter(), Counter()
        for x, y, count in table:
            if any(type(v) is not int for v in (x, y, count)) or count <= 0:
                raise ValueError("Expected integer levels and a positive integer count")
            cells[x, y] += count
            left[x] += count
            right[y] += count
        if not cells or (layers and layers[-1] != left):
            raise ValueError("Empty table or inconsistent shared marginal")
        if not layers:
            layers.append(left)
        layers.append(right)
        edges.append(cells)
    if not edges:
        raise ValueError("At least one adjacent table is required")
    return layers, edges


class _Flow:
    """Edmonds-Karp, preserving the current flow when adding new exit arcs."""

    def __init__(self):
        self.residual = defaultdict(dict)
        self.value = 0

    def arc(self, u, v, n):
        self.residual[u][v] = n
        self.residual[v][u] = 0

    def sent(self, u, v):
        return self.residual[v].get(u, 0)

    def maximize(self):
        while True:
            prev = {_S: None}
            q = deque([_S])
            while q and _T not in prev:
                u = q.popleft()
                for v, n in self.residual[u].items():
                    if n and v not in prev:
                        prev[v] = u
                        q.append(v)
            if _T not in prev:
                return self.value
            path = []
            v = _T
            while v != _S:
                u = prev[v]
                path.append((u, v))
                v = u
            delta = min(self.residual[u][v] for u, v in path)
            for u, v in path:
                self.residual[u][v] -= delta
                self.residual[v][u] += delta
            self.value += delta


def _network(layers, edges, cutoff=None):
    """Unrestricted forward arcs, or only arcs visiting passing scores."""
    f = _Flow()
    for x, n in sorted(layers[0].items()):
        if cutoff is None or x >= cutoff:
            f.arc(_S, (0, x), n)
    for i, cells in enumerate(edges):
        for (x, y), n in sorted(cells.items()):
            if cutoff is None or min(x, y) >= cutoff:
                f.arc((i, x), (i+1, y), n)
    return f


def _lower(layers, edges, cutoff=None):
    f = _network(layers, edges)
    exits = defaultdict(list)
    for i, layer in enumerate(layers):
        for x, n in layer.items():
            if cutoff is None or x < cutoff:
                exits[x].append(((i, x), n))
    for x in sorted(exits):
        for u, n in exits[x]:
            f.arc(u, _T, n)
        if cutoff is None:
            # Earlier exit totals stay fixed through all subsequent augmentations.
            f.maximize()
    if cutoff is not None:
        f.maximize()
    return f


def _upper(layers, edges, cutoff):
    f = _network(layers, edges, cutoff)
    for x, n in sorted(layers[-1].items()):
        if x >= cutoff:
            f.arc((len(edges), x), _T, n)
    f.maximize()
    return f


def bounds(tables, threshold):
    """Return (minimum, maximum) items with every score >= threshold."""
    _threshold(threshold)
    layers, edges = _layers(tables)
    return (sum(layers[0].values())-_lower(layers, edges, threshold).value,
            _upper(layers, edges, threshold).value)


def _complete(layers, edges, f):
    """Embed prefix flow in the given tables, then decompose without expanding counts."""
    graph = defaultdict(dict)

    def add(u, v, n):
        if n:
            graph[u][v] = n

    # State 1 follows the marked prefix. State 0 follows the remaining slots.
    for x, n in sorted(layers[0].items()):
        k = f.sent(_S, (0, x))
        add(_S, (0, x, 1), k)
        add(_S, (0, x, 0), n-k)
    for i, cells in enumerate(edges):
        for (x, y), n in sorted(cells.items()):
            k = f.sent((i, x), (i+1, y))
            add((i, x, 1), (i+1, y, 1), k)
            add((i, x, 0), (i+1, y, 0), n-k)
    for i, layer in enumerate(layers):
        for x, n in sorted(layer.items()):
            add((i, x, 1), (i, x, 0), f.sent((i, x), _T))
            if i == len(edges):
                add((i, x, 0), _T, n)

    result = Counter()
    while graph[_S]:
        u = _S
        path, scores = [], []
        while u != _T:
            v = next(iter(graph[u]))
            path.append((u, v))
            if v != _T and v[0] == len(scores):
                scores.append(v[1])
            u = v
        delta = min(graph[u][v] for u, v in path)
        for u, v in path:
            graph[u][v] -= delta
            if not graph[u][v]:
                del graph[u][v]
        result[tuple(scores)] += delta
    return sorted(result.items())


def lower_witness(tables):
    """One list of (score_tuple, count) attaining ALL pointwise lower bounds."""
    layers, edges = _layers(tables)
    return _complete(layers, edges, _lower(layers, edges))


def upper_witness(tables, threshold):
    """One list of (score_tuple, count) attaining the upper bound at one cutoff."""
    _threshold(threshold)
    layers, edges = _layers(tables)
    return _complete(layers, edges, _upper(layers, edges, threshold))
