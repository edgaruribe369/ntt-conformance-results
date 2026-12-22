"""Exercise the installed-style module entry point using local fixtures only."""
from html.parser import HTMLParser
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


class CheckReport(HTMLParser):
    """Check the report's nesting and external resource contract."""
    def __init__(self):
        super().__init__()
        self.stack = []
        self.tags = []
        self.remote = []

    def handle_starttag(self, tag, attrs):
        self.tags.append(tag)
        if tag != "meta":
            self.stack.append(tag)
        if tag in {"script", "link", "object", "iframe"} or any(
                key in {"src", "href", "action"} or key.startswith("on") for key, _ in attrs):
            self.remote.append(tag)

    def handle_endtag(self, tag):
        if self.stack.pop() != tag:
            raise AssertionError("Mismatched HTML tags")


class CliTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.out = self.root / "PrivateOutput"
        self.inputs = ["--roster", "examples/roster.csv", "--observations",
                       "examples/observations.csv", "--hops", "edge,origin"]

    def invoke(self, args, code):
        run = subprocess.run([sys.executable, "-B", "-m", "pqaudit", *args],
                             cwd=ROOT, capture_output=True, text=True, check=False)
        self.assertEqual(run.returncode, code, run.stderr)
        self.assertEqual(run.stderr, "")
        for word in (str(self.root), "Private", "r001", "X25519", "Traceback"):
            self.assertNotIn(word, run.stdout)
        result = json.loads(run.stdout)
        if code == 2:
            self.assertEqual(set(result), {"error"})
        return result

    def saved_html(self, result):
        self.assertEqual(set(p.name for p in self.out.iterdir()), {"report.json", "report.html"})
        self.assertEqual(json.loads((self.out / "report.json").read_text("utf-8")), result)
        html = (self.out / "report.html").read_text("utf-8")
        parser = CheckReport()
        parser.feed(html)
        parser.close()
        self.assertFalse(parser.stack)
        self.assertFalse(parser.remote)
        for tag in ("title", "main", "h1", "table"):
            self.assertEqual(parser.tags.count(tag), 1)
        for word in (str(self.root), "Private", "r001", "X25519", "http:", "https:", "@import"):
            self.assertNotIn(word, html)
        self.assertIn(result["decision"], html)
        return html

    def test_example(self):
        result = self.invoke([*self.inputs, "--target", "93", "--max-moved", "0",
                              "--out", self.out], 0)
        self.assertEqual(result["decision"], "MEETS")
        self.assertEqual((result["lower"], result["upper"], result["required"]), (38, 39, 38))
        self.assertEqual(result["first_ambiguous_budget"], 2)
        self.assertEqual(result["hops"]["edge"]["missing"], 1)
        self.assertEqual(result["hops"]["origin"]["unknown"], 1)
        html = self.saved_html(result)
        for word in ("38 – 39", "Target 93%", "First ambiguity budget", "2 rows",
                     "Of which missing", "Reported groups remain unknown"):
            self.assertIn(word, html)

    def test_unresolved_moved_rows(self):
        result = self.invoke([*self.inputs, "--target", "93", "--max-moved", "2",
                              "--out", self.out], 3)
        self.assertEqual((result["lower"], result["upper"], result["decision"]),
                         (37, 39, "UNRESOLVED"))
        self.assertIn("37 – 39", self.saved_html(result))

    def test_below_no_output(self):
        result = self.invoke([*self.inputs, "--target", "97.50000000000000001"], 1)
        self.assertEqual(result["required"], 40)
        self.assertEqual(result["decision"], "BELOW")
        self.assertIsNone(result["first_ambiguous_budget"])
        self.assertEqual(list(self.root.iterdir()), [])

    def test_one_hop_reported(self):
        roster, obs = self.root / "PrivateRoster", self.root / "PrivateObservations"
        roster.write_text("request_id\nPrivateID\nPrivateID2\n", encoding="utf-8")
        obs.write_text("request_id,hop,group,source\nPrivateID,edge,4588,reported\n"
                       "PrivateID2,edge,PrivateGroup,unknown\n", encoding="utf-8")
        args = ["--roster", roster, "--observations", obs, "--hops", "edge", "--target", "50"]
        self.assertEqual(self.invoke(args, 3)["lower"], 0)
        result = self.invoke([*args, "--trust-reported", "--out", self.out], 0)
        self.assertEqual(result["lower"], 1)
        html = self.saved_html(result)
        self.assertIn("Reported groups were accepted", html)
        self.assertNotIn("First ambiguity budget", html)

    def test_no_overwrite(self):
        self.out.mkdir()
        prior = self.out / "report.json"
        prior.write_text("previous", encoding="utf-8")
        self.invoke([*self.inputs, "--target", "93", "--out", self.out], 2)
        self.assertEqual(prior.read_text(encoding="utf-8"), "previous")
        self.assertEqual(list(self.out.iterdir()), [prior])

    def test_private_diagnostics(self):
        for extra in ([], ["--target", "Private"], ["--target", "93", "--max-moved", "Private"],
                      ["--target", "93", "--Private"], ["--target", "93", "--max-moved", "41"],
                      ["--target", "93", "--roster", self.root / "PrivateFile"]):
            with self.subTest(options=extra):
                self.invoke([*self.inputs, "--out", self.out, *extra], 2)
                self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
