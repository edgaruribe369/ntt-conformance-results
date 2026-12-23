"""Two small engineering checks inspired by anthropics/crypto-notes.

Note 11, README, "A contract needs more than a backup leaf" (lines 17-21).
Note 12, README, "Hashes move the checks into the proof" (lines 25-37).

These are independent policy and accounting examples. They do not process
transactions, implement signatures, validate proofs or model a consensus rule.
"""

from dataclasses import dataclass
from fractions import Fraction
import unittest


@dataclass(frozen=True)
class Right:
    """The named holder acts with exactly these additional approvers."""

    holder: str
    action: str
    coapprovers: frozenset[str] = frozenset()


@dataclass(frozen=True)
class Route:
    """A synthetic backup route, with worst-case completion in whole blocks."""

    right: Right
    blocks: int


def check_continuity(required: dict[Right, int], backups: list[Route]) -> None:
    """Enforce exact permission parity and an inclusive deadline for each right.

    All timings are relative to the same switch event. Callers supply bounds
    including relay, confirmation and any safety margin. A backup may offer
    several routes for a right. At least one must be timely. This deliberately
    treats each approval set as a separate permission, with no script semantics.
    """
    if not required:
        raise ValueError("empty policy")
    for n in [*required.values(), *(r.blocks for r in backups)]:
        if type(n) is not int or n < 0:
            raise ValueError("expected nonnegative whole blocks")
    fastest = {}
    for route in backups:
        if route.right not in required:
            raise ValueError(f"unapproved right: {route.right}")
        fastest[route.right] = min(fastest.get(route.right, route.blocks), route.blocks)
    for right, deadline in required.items():
        if right not in fastest:
            raise ValueError(f"missing right: {right}")
        if fastest[right] > deadline:
            raise ValueError(f"late completion: {right}")


class ContinuityTests(unittest.TestCase):
    alice = Right("Alice", "exit")
    bob = Right("Bob", "exit")
    joint = Right("Alice", "exit", frozenset({"Bob"}))

    def setUp(self):
        self.required = {self.alice: 8, self.bob: 10}

    def test_exact_deadline_is_inclusive(self):
        check_continuity(self.required, [Route(self.alice, 8), Route(self.bob, 10)])

    def test_fastest_of_equivalent_routes_is_enough(self):
        check_continuity(self.required, [
            Route(self.alice, 12), Route(self.alice, 6), Route(self.bob, 7)
        ])

    def test_missing_second_participant_exit(self):
        with self.assertRaisesRegex(ValueError, "missing right"):
            check_continuity(self.required, [Route(self.alice, 1)])

    def test_new_cosigner_does_not_preserve_independence(self):
        with self.assertRaisesRegex(ValueError, "unapproved right"):
            check_continuity(self.required, [Route(self.joint, 1), Route(self.bob, 1)])

    def test_no_additional_unilateral_permission(self):
        with self.assertRaisesRegex(ValueError, "unapproved right"):
            check_continuity({self.joint: 8}, [Route(self.joint, 3), Route(self.alice, 3)])

    def test_one_block_late(self):
        with self.assertRaisesRegex(ValueError, "late completion"):
            check_continuity(self.required, [Route(self.alice, 9), Route(self.bob, 1)])

    def test_invalid_deadline_and_duration(self):
        for n in [-1, 2.5, True]:
            with self.subTest(n=n), self.assertRaises(ValueError):
                check_continuity({self.alice: n}, [Route(self.alice, 1)])
            with self.subTest(n=n), self.assertRaises(ValueError):
                check_continuity({self.alice: 1}, [Route(self.alice, n)])


@dataclass(frozen=True)
class ProofSizes:
    """Reported size of one proof sent for merging and one final proof, in bytes."""

    merge_bytes: int
    final_bytes: int

    def final_share(self, payments: int) -> Fraction:
        """Mean bytes per payment for one shared final proof only.

        Excludes merge traffic, payment records and encrypted payee messages.
        Fraction preserves exact arithmetic on the source's rounded inputs.
        """
        if type(payments) is not int or payments <= 0:
            raise ValueError("expected a positive whole payment count")
        return Fraction(self.final_bytes, payments)


# Note 12, README table. Decimal kB = 1,000 bytes. These are source figures,
# not local measurements. The merging column is a separate transport cost.
SIZES = {
    "Tachyon": ProofSizes(6_200, 17_700),
    "Hashes": ProofSizes(81_000, 60_000),
    "Lattice folding": ProofSizes(286_000, 84_000),
}


class ProofAccountingTests(unittest.TestCase):
    def test_final_proof_share_by_batch_size(self):
        cases = {
            "Tachyon": (354, Fraction(177, 5)),
            "Hashes": (1_200, 120),
            "Lattice folding": (1_680, 168),
        }
        for name, (at_50, at_500) in cases.items():
            with self.subTest(design=name):
                self.assertEqual(SIZES[name].final_share(50), at_50)
                self.assertEqual(SIZES[name].final_share(500), at_500)

    def test_single_payment_bears_whole_final_proof(self):
        self.assertEqual(SIZES["Hashes"].final_share(1), 60_000)

    def test_merge_traffic_excluded_from_shared_cost(self):
        first = SIZES["Hashes"]
        other = ProofSizes(first.merge_bytes * 2, first.final_bytes)
        self.assertEqual(first.final_share(500), other.final_share(500))

    def test_no_per_payment_rounding_loss(self):
        for sizes in SIZES.values():
            self.assertEqual(sizes.final_share(7) * 7, sizes.final_bytes)

    def test_invalid_batch_size(self):
        for n in [0, -1, 2.5, True]:
            with self.subTest(n=n), self.assertRaises(ValueError):
                SIZES["Hashes"].final_share(n)


if __name__ == "__main__":
    unittest.main()
