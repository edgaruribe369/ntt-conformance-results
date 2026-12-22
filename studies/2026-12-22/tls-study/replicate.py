"""Record two new local runs and separate run receipts, with no key material."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import uuid

HERE = Path(__file__).resolve().parent

def now():
    return datetime.now(timezone.utc).isoformat()


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("Usage: python3 -B replicate.py NEW_DIRECTORY LAB26 LAB27")
    folder = Path(sys.argv[1])
    folder.mkdir()
    binaries = [Path(f).resolve() for f in sys.argv[2:]]
    for label in ("observed","repeated"):
        dest = folder / (label + ".jsonl")
        receipt = dict(run_id=str(uuid.uuid4()), start_utc=now(), os=platform.system(),
                       architecture=platform.machine(), python=platform.python_version(),
                       binaries_sha256=[digest(x) for x in binaries],
                       source_sha256={n:digest(HERE/n) for n in ("lab.go","client.js","run.py","replicate.py")})
        subprocess.run([sys.executable,"-B",HERE/"run.py","--pairs","16","--out",dest,*binaries],
                       check=True,timeout=180)
        receipt.update(end_utc=now(), records=len(dest.read_text().splitlines()),
                       events_sha256=digest(dest))
        (folder / (label + ".json")).write_text(json.dumps(receipt,indent=2)+"\n")
