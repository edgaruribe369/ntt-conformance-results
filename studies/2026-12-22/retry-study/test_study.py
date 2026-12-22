"""Regression checks for the local report policy. Edgar Uribe."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import unittest

from check import classify
from study import HERE, grid, paired, counts, FIELDS, slot


class ReportChecks(unittest.TestCase):
    def setUp(self):
        self.rows = [slot(i,"pass")[0] for i in range(4)]

    def test_control(self):
        self.assertEqual(classify(self.rows),"CLEAN")
        self.assertEqual(classify(self.rows[1:]+slot(0,"recover")),"RECOVERED")
        self.assertEqual(classify(self.rows[:2]+slot(2,"skip")+self.rows[3:]),"CLEAN")

    def test_invalid(self):
        for invalid in [None,{},[],dict(self.rows[0],attempt=True),dict(self.rows[0],case=[]),
                        dict(self.rows[0],extra=True),dict(self.rows[0],outcome="UNKNOWN")]:
            with self.subTest(invalid=invalid):
                self.assertEqual(classify([invalid]+self.rows[1:]),"BLOCK")

    def test_approval_bound(self):
        rows = list(grid())
        self.assertEqual(len(rows),9**4)
        self.assertEqual(counts(rows,FIELDS)[3],0)
        self.assertEqual(counts(list(paired(rows)),"final")[3],24)
        for field in FIELDS:
            self.assertGreater(counts(rows,[f for f in FIELDS if f!=field])[3],0)

    def test_saved_csv(self):
        saved = (HERE/"results.csv").read_text()
        self.assertEqual(len(list(csv.DictReader(saved.splitlines()))),99)
        self.assertEqual(subprocess.check_output([sys.executable,"-B",HERE/"study.py"],text=True),saved)

    def test_unseen_labels(self):
        cases = json.loads((HERE/"holdout/cases.json").read_text())
        self.assertEqual(len(cases),24)
        for row in cases:
            with self.subTest(name=row["name"]):
                self.assertEqual(classify(row["events"]),row["expected"])


if __name__ == "__main__":
    unittest.main()
