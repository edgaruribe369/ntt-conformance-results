"""Local replay, Python 3.12. No sockets, third-party packages or file writes."""
import csv
import io
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def run(folder, args):
    return subprocess.check_output([sys.executable, "-B", *args],
                                  cwd=HERE/folder, text=True, timeout=60)


def compare(folder, args, saved):
    out = run(folder, args)
    reference = (HERE/folder/saved).read_text()
    if saved.endswith(".json"):
        equal = json.loads(out) == json.loads(reference)
    else:
        equal = list(csv.reader(io.StringIO(out))) == list(csv.reader(io.StringIO(reference)))
    if not equal:
        raise SystemExit("Result mismatch in " + folder)
    print("PASS",folder,saved)


if __name__ == "__main__":
    for folder in ("retry-study","rollup-study","bounds-study"):
        run(folder,["-m","unittest","-q"])
        print("PASS",folder,"unit tests")
    compare("pool-study",["audit.py"],"results.csv")
    compare("h2-study",["audit.py"],"results.csv")
    compare("eligibility-study",["audit.py"],"results.json")
    compare("hops-study",["audit.py"],"results.json")
    compare("bounds-study",["bounds.py","example.csv","--required","93"],"result.csv")
    print("To repeat the live TLS study, follow tls-study/README.md.")
