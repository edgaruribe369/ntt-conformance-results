"""Run from any directory using Python 3.11+ with assertions enabled."""
import csv
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import shutil

ROOT = Path(__file__).resolve().parent


def run(folder, script, *args):
    print(f"Testing {script} in {folder.name}", flush=True)
    subprocess.run([sys.executable,"-B",script,*args],cwd=folder,check=True)


def verify():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("run with assertions enabled")
    with (ROOT/"selection.csv").open(encoding="utf-8") as f:
        rows=list(csv.DictReader(f))
    assert [int(r["number"]) for r in rows]==list(range(1,223))
    assert {int(r["number"]) for r in rows if r["decision"]=="selected"}=={206,208}
    for path in ("03-balanced-readouts","04-shared-noise"):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)/path
            shutil.copytree(ROOT/path,folder)
            if path.startswith("03"):
                run(folder,"audit.py","--write-csv","-v")
                assert (folder/"supports.csv").read_bytes()==(ROOT/path/"supports.csv").read_bytes()
                run(folder,"study.py","--check","-v")
                run(folder,"availability.py","--check")
            else:
                run(folder,"audit.py","-v")
                run(folder,"study.py","--check")
                run(folder,"patterns.py","--check")
                run(folder,"sampler.py")
    run(ROOT,"figures-next.py","--check")
    print("Both new suites, source selection, CSV tables and figures passed.")
    # SHA256SUMS covers the merged collection, so it can also be verified after
    # downloading a single article by checking only the paths that are present.
    checks=ROOT/"SHA256SUMS"
    if checks.exists():
        count=0
        for line in checks.read_text().splitlines():
            digest,name=line.split("  ",1)
            f=ROOT/name
            if f.exists():
                assert sha256(f.read_bytes()).hexdigest()==digest,name
                count+=1
        print("Verified",count,"available files against SHA256SUMS.")


if __name__=="__main__":
    verify()
