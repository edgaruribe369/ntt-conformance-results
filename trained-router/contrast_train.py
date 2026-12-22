# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Fresh, untouched seeds for the follow-up. Use a new local output directory."""
from pathlib import Path
import argparse
import numpy as np
import json

from train import corpus, fit

FRESH = tuple(range(401,413))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("corpus", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    args.output.mkdir(mode=0o700)
    raw = corpus(args.corpus)
    for seed in FRESH:
        w, losses = fit(raw, seed)
        np.savez(args.output/f"{seed}.npz", **w)
        (args.output/f"{seed}.json").write_text(json.dumps(losses)+"\n")
        print(seed, losses[-1], flush=True)
