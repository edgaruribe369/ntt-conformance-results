"""Check provenance of the normalized result files. No network activity."""
from datetime import datetime
from hashlib import sha256
from pathlib import Path
import json
import unittest

ROOT = Path(__file__).resolve().parent


class Receipts(unittest.TestCase):
    def test_receipts(self):
        seen = set()
        for stem in ("observed","repeated"):
            receipt = json.loads((ROOT/(stem+".json")).read_text())
            self.assertNotIn(receipt["run_id"],seen)
            seen.add(receipt["run_id"])
            self.assertLess(datetime.fromisoformat(receipt["start_utc"]),
                            datetime.fromisoformat(receipt["end_utc"]))
            log = (ROOT/(stem+".jsonl")).read_bytes()
            self.assertEqual(receipt["records"],len(log.splitlines()))
            self.assertEqual(receipt["events_sha256"],sha256(log).hexdigest())
            self.assertEqual(set(receipt["source_sha256"]),{"replicate.py","lab.go","client.js","run.py"})
            for name,digest in receipt["source_sha256"].items():
                self.assertEqual(sha256((ROOT/name).read_bytes()).hexdigest(),digest)


if __name__ == "__main__":
    unittest.main()
