"""Count constrained source words compatible with a cyclic comparison log."""
from itertools import product
from collections import Counter
import unittest


def multiplicity(y, k, cap=None):
    """Count all preimages, or return min(cap, count) if a cap is set."""
    if type(k) is not int or k < 2 or not y or len(y) % k:
        raise ValueError("expected complete passes of width k >= 2")
    if set(y) - {"0", "1"}:
        raise ValueError("not a binary string")
    if cap is not None and (type(cap) is not int or cap < 1):
        raise ValueError("cap must be a positive integer")
    n = len(y)
    offsets = [0] * n
    for i, bit in enumerate(y):
        next_value = offsets[i] ^ int(bit)
        if i + k < n:
            offsets[i + k] = next_value
        elif next_value:
            return 0
    counts = [[1, 0], [0, 1]]
    for i in range(k):
        allowed = [[True, True], [True, True]]
        for j in range(i, n, k):
            allowed[1 ^ offsets[j]][1 ^ offsets[(j+1) % n]] = False
        counts = [[sum(counts[a][b] for b in (0, 1) if allowed[b][c])
                   for c in (0, 1)] for a in (0, 1)]
        if cap is not None:
            counts = [[min(z, cap) for z in row] for row in counts]
    total = counts[0][0] + counts[1][1]
    return min(total, cap) if cap is not None else total


class Tests(unittest.TestCase):
    def test_all_observations(self):
        for n in range(2, 13):
            words = [''.join(bits) for bits in product("01", repeat=n)]
            for k in range(2, n+1):
                if n % k:
                    continue
                frequencies = Counter(''.join(str(int(x[i] != x[(i+k) % n]))
                                               for i in range(n))
                                      for x in words if "11" not in x + x[0])
                for y in words:
                    self.assertEqual(multiplicity(y, k), frequencies[y])
                    self.assertEqual(multiplicity(y, k, 2), min(2, frequencies[y]))

    def test_bound_and_example(self):
        self.assertEqual(multiplicity("11001100", 4), 2)
        self.assertEqual(multiplicity("0" * 4096, 128), 562882766124611619513723647)
        self.assertEqual(multiplicity("0" * 35840, 1024, 2), 2)

    def test_input(self):
        for y, k, cap in [("", 2, 2), ("01", 1, 1), ("01", 2, 0), ("11a0", 2, 2), ("000", 2, 1)]:
            with self.assertRaises(ValueError):
                multiplicity(y, k, cap)


if __name__ == "__main__":
    unittest.main()
