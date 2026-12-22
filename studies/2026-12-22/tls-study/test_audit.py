"""Check the saved-report validator with altered in-memory copies."""
import unittest
import json
from audit import HERE, audit, projection


class Checks(unittest.TestCase):
    def setUp(self):
        self.rows = [json.loads(x) for x in (HERE/"observed.jsonl").read_text().splitlines()]

    def test_complete(self):
        self.assertEqual(sum(audit(self.rows).values()), 256)

    def test_missing(self):
        with self.assertRaises(ValueError):
            audit(self.rows[:-1])

    def test_duplicate(self):
        self.rows[-1] = self.rows[0]
        with self.assertRaises(ValueError):
            audit(self.rows)

    def test_metadata(self):
        for k,v in (("verified", False), ("echo", False), ("client_group",None),
                    ("resumed", True), ("selected_psk", True), ("current_share",4588)):
            with self.subTest(field=k), self.assertRaises(ValueError):
                audit([{**self.rows[0], k:v}] + self.rows[1:])

    def test_order(self):
        self.assertEqual(audit(self.rows), audit(reversed(self.rows)))

    def test_minimum(self):
        self.assertEqual(projection(self.rows, ("cipher",)), (1,1,512,256))
        self.assertEqual(projection(self.rows, ("client_group",)), (2,0,0,0))


if __name__ == "__main__":
    unittest.main()
