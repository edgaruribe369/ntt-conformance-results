"""Exhaustive reference for small multicast trees.
Copyright (c) 2026 Edgar Uribe
SPDX-License-Identifier: MIT
"""


def partitions(n, b):
    """Generate each partition of 0,...,n-1 with classes of size at most b once."""
    if n < 0 or b < 1:
        raise ValueError("invalid population or capacity")
    blocks = []

    def visit(i):
        if i == n:
            yield tuple(tuple(block) for block in blocks)
            return
        for block in blocks:
            if len(block) < b:
                block.append(i)
                yield from visit(i + 1)
                block.pop()
        blocks.append([i])
        yield from visit(i + 1)
        blocks.pop()

    yield from visit(0)


def score(groups, paths, F):
    """Count the bytes of independent full views sent once per used edge."""
    return sum(F(len(g)) * len(set().union(*(paths[u] for u in g))) for g in groups)


if __name__ == "__main__":
    for n, expected in enumerate((1, 1, 2, 5, 15, 52, 203, 877, 4140)):
        p = list(partitions(n, max(n, 1)))
        assert len(set(p)) == len(p) == expected
    tree = [{0, 1}, {0, 2}, {0, 3}]
    test = lambda partition: score(partition, tree, lambda size: 10 + 3 * size)
    assert [test(p) for p in partitions(3, 3)] == [76, 74, 74, 74, 78]
    print("Reference checks passed.")
