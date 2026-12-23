"""Nominal decimal kB. Notes 5 (V192), 13 (VRF comparison), FIPS 204 table 2.
No protocols implemented. A traffic comparison alone cannot pick a design.
"""
from base64 import b64encode
from dataclasses import dataclass
import unittest


@dataclass(frozen=True)
class Traffic:
    key: int
    payload: int

    def bytes_for(self, operations, downloads=1):
        if any(type(x) is not int or x < 0 for x in (operations, downloads)):
            raise ValueError("counts must be whole nonnegative numbers")
        return self.key * downloads + self.payload * operations


ASCON = Traffic(56, 3464)
LATTICE = Traffic(323000, 886)
V192 = Traffic(415000, 62500)


def first_smaller(downloads=1):
    """Number of proofs giving a strictly smaller lattice total under this model."""
    if type(downloads) is not int or downloads < 0:
        raise ValueError("use a whole nonnegative count of key downloads")
    return (LATTICE.key - ASCON.key) * downloads // (ASCON.payload - LATTICE.payload) + 1


class BudgetTests(unittest.TestCase):
    def test_crossing_is_strict(self):
        self.assertEqual(first_smaller(), 126)
        self.assertEqual(LATTICE.bytes_for(125)-ASCON.bytes_for(125), 694)
        self.assertEqual(ASCON.bytes_for(126)-LATTICE.bytes_for(126), 1884)

    def test_cache_lifetime(self):
        self.assertEqual(first_smaller(0), 1)
        self.assertEqual(first_smaller(2), 251)
        for downloads in (1, 2, 10, 100):
            boundary = first_smaller(downloads)
            self.assertGreaterEqual(LATTICE.bytes_for(boundary-1, downloads),
                                    ASCON.bytes_for(boundary-1, downloads))
            self.assertLess(LATTICE.bytes_for(boundary, downloads),
                            ASCON.bytes_for(boundary, downloads))

    def test_refetch_each_operation(self):
        for n in (1, 126, 500):
            self.assertGreater(LATTICE.bytes_for(n,n), ASCON.bytes_for(n,n))

    def test_nominal_oprf_traffic(self):
        self.assertEqual(V192.bytes_for(1), 477500)
        self.assertEqual(V192.bytes_for(100), 6665000)
        self.assertEqual(V192.bytes_for(100,100), 47750000)

    def test_invalid_counts(self):
        for invalid in (-1, 0.2, True):
            with self.assertRaises(ValueError):
                first_smaller(invalid)
            with self.assertRaises(ValueError):
                ASCON.bytes_for(invalid)

    def test_padded_base64_signature_field(self):
        # A synthetic field only. test_pqc and test_classical check raw sizes.
        for raw, expected in [(64,88), (384,512), (2420,3228), (3309,4412), (4627,6172),
                              (7856,10476), (17088,22784)]:
            self.assertEqual(len(b64encode(bytes(raw))), expected)
        self.assertLess(3309,4096)
        self.assertGreater(len(b64encode(bytes(3309))),4096)


if __name__ == "__main__":
    unittest.main()
