"""A single authority allocates synthetic tickets (notes 1, 6, 8, 9 and 10).
No secret shares, credentials or signing operations. Each claim opens a new DB connection.
"""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile
from threading import Barrier
import unittest


def reserve(path, epoch, unit, job):
    """Commit exactly once before handing out permission to use a unit."""
    if any(type(s) is not str or not s.strip() for s in (epoch, unit, job)):
        raise ValueError("all labels must be nonempty strings")
    with closing(sqlite3.connect(path, timeout=10)) as db, db:
        changed = db.execute("UPDATE units SET job=? WHERE epoch=? AND unit=? "
                             "AND job IS NULL", (job, epoch, unit)).rowcount
    return changed == 1


def authorize(roster, voters, quorum):
    """Labels stand in for identities already authenticated elsewhere."""
    if type(quorum) is not int or not 1 <= quorum <= len(roster):
        raise ValueError("unreachable quorum")
    names = set(voters)
    return names <= set(roster) and len(names) >= quorum


class CoordinatorTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "units.db"
        with closing(sqlite3.connect(self.path)) as db, db:
            db.execute("CREATE TABLE units (epoch TEXT NOT NULL, unit TEXT NOT NULL, "
                       "job TEXT, PRIMARY KEY (epoch, unit))")
            db.executemany("INSERT INTO units (epoch,unit) VALUES (?,?)",
                           [("e1","u1"), ("e1","u2"), ("e2","u1")])

    def test_only_one_reservation_commits(self):
        barrier = Barrier(8, timeout=15)
        def run(i):
            barrier.wait()
            return reserve(self.path, "e1", "u1", f"job{i}")
        with ThreadPoolExecutor(max_workers=8) as pool:
            result = list(pool.map(run, range(8)))
        self.assertEqual(sum(result), 1)
        with closing(sqlite3.connect(self.path)) as db:
            used = db.execute("SELECT job FROM units WHERE job IS NOT NULL").fetchall()
        self.assertEqual(used, [(f"job{result.index(True)}",)])

    def test_spent_after_reopen(self):
        self.assertTrue(reserve(self.path, "e1", "u1", "aborted"))
        self.assertFalse(reserve(self.path, "e1", "u1", "aborted"))
        self.assertFalse(reserve(self.path, "e1", "u1", "other"))

    def test_exhaustion_does_not_recycle(self):
        for unit in ("u1", "u2"):
            self.assertTrue(reserve(self.path, "e1", unit, unit))
        for unit in ("u1", "u2", "u3"):
            self.assertFalse(reserve(self.path, "e1", unit, "next"))

    def test_epochs_require_explicit_provisioning(self):
        for e in ("e1", "e2"):
            self.assertTrue(reserve(self.path, e, "u1", "job"))
        self.assertFalse(reserve(self.path, "e3", "u1", "job"))

    def test_empty_label_is_invalid(self):
        for invalid in (None, "", "   "):
            with self.assertRaises(ValueError):
                reserve(self.path, "e1", "u1", invalid)

    def test_distinct_authorized_voters_only(self):
        roster = {"a", "b", "c"}
        self.assertTrue(authorize(roster, ["c", "b"], 2))
        self.assertFalse(authorize(roster, ["b", "b"], 2))
        self.assertFalse(authorize(roster, ["b", "outsider"], 2))
        for invalid in (0, 4, True):
            with self.assertRaises(ValueError):
                authorize(roster, ["a"], invalid)


if __name__ == "__main__":
    unittest.main()
