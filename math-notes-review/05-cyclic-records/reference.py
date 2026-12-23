"""Lexicographic reference for indexed cyclic records, Python 3.10+.

encode(x, k, m) returns (y, r). decode(y, r, k, m) restores x.
Words are binary strings in index order. Ranks are zero-based integers.
Use --write-csv to regenerate reference.csv or --check to verify it.
"""
import argparse
import csv
from functools import lru_cache
from io import StringIO
from itertools import product
from pathlib import Path
import unittest


def require_word(s, k, m):
    if type(k) is not int or k < 2 or type(m) is not int or m < 1:
        raise ValueError("expected integer k >= 2 and m >= 1")
    if not isinstance(s, str) or len(s) != k*m or set(s) - {"0", "1"}:
        raise ValueError("expected exactly k*m binary digits in index order")


@lru_cache(maxsize=16, typed=True)
def counts(k, y0):
    """C[i][first][last] counts legal completions after i prefix digits."""
    if type(k) is not int or k < 2 or type(y0) is not int or y0 not in (0, 1):
        raise ValueError("expected integer k >= 2 and a binary y0")
    C = [None] * (k + 1)
    # At length k the next source bit is first XOR y0, including when m = 1.
    C[k] = tuple((1, 1 - (first ^ y0)) for first in (0, 1))
    for i in range(k - 1, 0, -1):
        C[i] = tuple((zero + one, zero) for zero, one in C[i + 1])
    return tuple(C)


def prefix_count(k, y0):
    row = counts(k, y0)[1]
    return row[0][0] + row[1][1]


def rank(prefix, y0):
    """Rank a prefix using only the first comparison, before later checks."""
    if not isinstance(prefix, str):
        raise ValueError("missing binary prefix")
    k = len(prefix)
    require_word(prefix, k, 1)
    C = counts(k, y0)
    first = int(prefix[0])
    if "11" in prefix or not C[k][first][int(prefix[-1])]:
        raise ValueError("inadmissible prefix")
    # Every 1 skips the completions with 0 at the first differing digit.
    return sum(C[i + 1][first if i else 0][0]
               for i, bit in enumerate(prefix) if bit == "1")


def unrank(k, y0, r):
    C = counts(k, y0)
    if type(r) is not int or not 0 <= r < prefix_count(k, y0):
        raise ValueError("missing or out-of-range reference")
    digits = []
    for i in range(k):
        # A 0 is always allowed after the previous digit. At i=0 it sets first.
        zeros = C[i + 1][digits[0] if i else 0][0]
        digits.append(int(r >= zeros))
        if digits[-1]:
            r -= zeros
    return "".join(map(str, digits))


def comparisons(x, k):
    return "".join("1" if a != b else "0" for a, b in zip(x, x[k:] + x[:k]))


def encode(x, k, m):
    require_word(x, k, m)
    if "11" in x + x[0]:
        raise ValueError("adjacent ones in cyclic source")
    y = comparisons(x, k)
    return y, rank(x[:k], int(y[0]))


def decode(y, r, k, m):
    """Reject inconsistent pairs, including failures at the cyclic seam."""
    require_word(y, k, m)
    bits = list(unrank(k, int(y[0]), r))
    for bit in y[:-k]:
        bits.append(str(int(bits[-k]) ^ int(bit)))
    x = "".join(bits)
    if "11" in x + x[0] or comparisons(x, k) != y:
        raise ValueError("record and reference are inconsistent")
    return x


def lucas(k):
    a, b = 2, 1
    for _ in range(k):
        a, b = b, a + b
    return a


def render():
    out = StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("k", "L_k", "prefixes_y0_1", "reference_bits", "bits_saved"))
    for power in range(3, 11):
        k = 1 << power
        size = lucas(k)
        bits = (size - 1).bit_length()  # Exact ceiling, also for powers of two.
        writer.writerow((k, size, prefix_count(k, 1), bits, k - bits))
    return out.getvalue().encode("ascii")


class ReferenceTests(unittest.TestCase):
    def test_prefix_order(self):
        for k in range(2, 13):
            for y0 in (0, 1):
                prefixes = ["".join(p) for p in product("01", repeat=k)
                            if "11" not in "".join(p) + str(int(p[0]) ^ y0)]
                self.assertEqual(prefix_count(k, y0), len(prefixes))
                self.assertLessEqual(len(prefixes), lucas(k))
                for r, p in enumerate(prefixes):
                    self.assertEqual(rank(p, y0), r)
                    self.assertEqual(unrank(k, y0, r), p)
                with self.assertRaises(ValueError):
                    unrank(k, y0, len(prefixes))

    def test_all_sources(self):
        for n in range(2, 15):
            for k in range(2, n + 1):
                if n % k:
                    continue
                m = n // k
                fibers = {}
                for word in range(1 << n):
                    if word & (word >> 1) or (word & 1 and word >> (n - 1)):
                        continue
                    x = format(word, f"0{n}b")
                    y, r = encode(x, k, m)
                    direct = "".join(str(int(x[i]) ^ int(x[(i+k) % n]))
                                     for i in range(n))
                    self.assertEqual(y, direct)
                    self.assertEqual(decode(y, r, k, m), x)
                    self.assertNotIn(r, fibers.setdefault(y, {}))
                    fibers[y][r] = x
                self.assertEqual(sum(map(len, fibers.values())), lucas(n))
                self.assertEqual(set(fibers["0"*n]), set(range(lucas(k))))
                self.assertEqual(max(map(len, fibers.values())), lucas(k))
                # Prefix ranks need not be contiguous after the full record check.
                if n <= 8:
                    for label in range(1 << n):
                        y = format(label, f"0{n}b")
                        for r in range(lucas(k)):
                            if r not in fibers.get(y, {}):
                                with self.assertRaises(ValueError):
                                    decode(y, r, k, m)

    def test_invalid_inputs(self):
        for s in (None, "", "00", "000", "00000", "00x0", b"0000"):
            with self.assertRaises(ValueError):
                encode(s, 2, 2)
            with self.assertRaises(ValueError):
                decode(s, 0, 2, 2)
        for s in ("1100", "1001", "0011"):
            with self.assertRaises(ValueError):
                encode(s, 2, 2)
        for k, m in ((1, 4), (2, 0), (None, 1), (2, 2.0), (4, True)):
            with self.assertRaises(ValueError):
                decode("0000", 0, k, m)
        for r in (None, -1, 3, "0", 0.0, True):
            with self.assertRaises(ValueError):
                decode("0000", r, 2, 2)
        for p, y0 in (("01", 1), ("101", 0), ("11", 0), ("1x", 0),
                      ("00", None), ("00", 2), (None, 0)):
            with self.assertRaises(ValueError):
                rank(p, y0)
        with self.assertRaises(ValueError):
            decode("0001", 0, 2, 2)  # Last comparison disagrees.
        with self.assertRaises(ValueError):
            decode("1111", 0, 2, 2)  # Would reconstruct 0011.

    def test_widths(self):
        for k in range(2, 1025):
            if k > 32 and k & (k - 1):
                continue
            size = prefix_count(k, 0)
            self.assertEqual(size, lucas(k))
            self.assertLessEqual(prefix_count(k, 1), size)
            width = (size - 1).bit_length()
            self.assertLess(1 << (width - 1), size)
            self.assertGreaterEqual(1 << width, size)

    def test_large_round_trip(self):
        k, m = 1024, 3
        for y0 in (0, 1):
            bits = ["1" if i % 2 == 0 and i % 13 < 7 else "0" for i in range(k*m)]
            bits[k] = str(1 ^ y0)
            x = "".join(bits)
            y, r = encode(x, k, m)
            self.assertEqual(int(y[0]), y0)
            self.assertEqual(decode(y, r, k, m), x)
        pair = ("0" * (k*m), lucas(k) - 1)
        self.assertEqual(encode(decode(*pair, k, m), k, m), pair)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write-csv", action="store_true")
    mode.add_argument("--check", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(ReferenceTests)
    if not unittest.TextTestRunner(verbosity=2 if args.verbose else 1).run(tests).wasSuccessful():
        raise SystemExit(1)
    if args.write_csv or args.check:
        path = Path(__file__).with_name("reference.csv")
        data = render()
        if args.write_csv:
            path.write_bytes(data)
        elif not path.is_file() or path.read_bytes() != data:
            raise SystemExit("reference.csv differs from recomputed data")
        print("wrote" if args.write_csv else "checked", path.name,
              len(data.splitlines()) - 1, "rows")
