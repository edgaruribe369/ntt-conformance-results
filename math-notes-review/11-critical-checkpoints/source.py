"""Compare the eight recorded aggregates to an existing raw Git checkout."""
from pathlib import Path
import hashlib
import json
import sys


def check(root):
    inputs=json.loads(Path(__file__).with_name("inputs.json").read_text())
    for entry in inputs["runs"]:
        path=root/entry["path"]
        raw=path.read_bytes()
        # Git's ordinary blob identifier checks that we have the pinned input.
        blob=b"blob "+str(len(raw)).encode()+b"\0"+raw
        if hashlib.sha1(blob).hexdigest()!=entry["sha"]:
            raise ValueError("Expected pinned Git blob for "+entry["path"])
        obj=json.loads(raw)
        def occurrences(o,key):
            if isinstance(o,dict):
                if key in o:
                    yield o[key]
                for v in o.values():
                    yield from occurrences(v,key)
            if isinstance(o,list):
                for v in o:
                    yield from occurrences(v,key)
        for key,value in entry["metric"].items():
            if value not in occurrences(obj,key):
                raise ValueError("Metric mismatch "+key+" in "+str(path))
        print(entry["key"],entry["sha"],"matches")


if __name__=="__main__":
    check(Path(sys.argv[1]))
