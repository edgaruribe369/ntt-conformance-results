# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Build marginal counts only, from a file or a pinned public GitHub download.

Source figures by Edgar Uribe, fair-merge, CC BY 4.0. See README.md.
The generated histogram data retain their separate attribution.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import HTTPRedirectHandler, build_opener

SHA = "9506c99cb05350da55eaccd8a80725576a0a567e"
DATA = f"edgaruribe369/fair-merge/{SHA}/exam/qwen4/results.json"
DIGEST = "c6e7b9a6f3dc11eb6e852d0715774aceb8c13b0079572db7b6eb6818b373de41"
METHODS = ("usual", "coin", "loud", "fp16")
SIZE = 371089


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def read(filename):
    if filename:
        with Path(filename).open("rb") as file:
            return file.read(SIZE+1)
    opener = build_opener(NoRedirect)
    with opener.open("https://raw.githubusercontent.com/"+DATA, timeout=40) as file:
        return file.read(SIZE+1)


def summarize(data):
    if len(data) != SIZE or sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected source data")
    source = json.loads(data)
    if source["positions"] != 240 or len(set(source["names"])) != 5 or source["smoke"]:
        raise ValueError("Unexpected experiment scope")
    histograms = []
    for adapter in source["names"]:
        counts = {}
        for method in METHODS:
            rows = source["texts"][adapter+"|"+method]
            if len(rows) != 52 or any(len(row) != 4 or row[3] != int(row[3])
                                      or not 0 <= row[3] <= 240 for row in rows):
                raise ValueError("Unexpected disagreement counts")
            counts[method] = [list(pair) for pair in sorted(Counter(int(row[3]) for row in rows).items())]
        histograms.append({"adapter": adapter, "counts": counts})
    return {"author": "Edgar Uribe",
            "license": "https://creativecommons.org/licenses/by/4.0/",
            "source": "https://github.com/edgaruribe369/fair-merge/blob/"+SHA+"/exam/qwen4/results.json",
            "sha256_original": DIGEST,
            "transformation": "Tabulate the fourth entry as [top-1 disagreement count, passage frequency]. Omit passage order, unmerged baseline and all other statistics.",
            "positions_per_passage": 240, "passages": 52, "histograms": histograms}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", help="Pinned results.json file. Omit to download.")
    print(json.dumps(summarize(read(parser.parse_args().file)), indent=2))
