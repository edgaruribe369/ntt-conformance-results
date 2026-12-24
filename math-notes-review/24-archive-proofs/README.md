# Where Should a Verifier Cache Archive Hashes?

**Paper 24 · Edgar Uribe · 23 December 2026 · AI-assisted working paper pending author and independent review**

[Paper, 12 pages](main.pdf) · [LaTeX](main.tex) · [Two prior-work reviews](PRIOR-WORK.md) · [Planner](planner.py) · [Offline checks](verify.py) · [Signed fixture](lab.py)

A verifier keeps the hashes of disjoint blocks covering a signed archive. It later requests records at known positions. How many extra hashes can the largest inclusion proof require? Which positions should the cache cover when both single-record and large requests matter?

On the [441-entry public manifest](manifest.txt) a 64-slot layout lowers the worst 64-record helper count from **174 to 144** compared with always splitting the widest block. Single-record cost rises from three to seven. For consecutive 64-record windows, the maximum rises from four to nine. The best layout depends on the service contract.

## Plan a cache

Run from this folder using Python 3.11 or newer. No third-party packages are needed for planning or offline verification.

```sh
python3 -B planner.py --records 441 --slots 64 --batch 64 --singleton 4 --up-to
python3 -B planner.py --height 20 --slots 256 --batch 256
python3 -B verify.py
```

The first result is **154 helper digests** or 4,928 bytes at 32 bytes each, within a 5 KiB helper allowance. Reducing the singleton limit to three raises the minimum to 169, above that allowance. The explicit plan includes interval widths and a worst request with zero-based positions. The height-only mode handles perfect archives without expanding them. It reports 2,945 digests in the second example. Omit `--up-to` to cover exactly the given number of records. The exact-size bound can decline when nearly all records are requested.

The planner assumes an immutable authenticated checkpoint and a full cover built by recursively splitting off the largest power of two strictly less than the interval length. It budgets digest bytes only. Keep a separate allowance for indices, records, root credentials, cache installation and transport. Do not apply the result to overlapping caches or other proof formats without checking their rules.

## Trade off routine scans against rare requests

[windows.csv](windows.csv) contains 54 layouts from [windows.py](windows.py). The optimizer minimizes total traffic across 378 consecutive windows subject to a hard cap for **every** set of at most 64 records. Filter for `limit=4` and `allowance=160` for a 64-slot plan that needs 1,123 helpers across all the windows. This is a separate optimization from the seven signed lab layouts. These figures are workload calculations.

## Repeat the signature and proof test

With Python's `cryptography` package and Node.js installed, run the following.

```sh
python3 -B lab.py
python3 -B study.py
tectonic main.tex
```

A fresh local P-256 key signs the checkpoint. Node checks it, verifies each of seven covers and reads all 3,591 batches with 233,198 requested records including repetitions. The counts must agree with [observations.csv](observations.csv). [versions.json](versions.json) records the tested software. The full public manifest is supplied once for the verifier to fetch selected bytes. This is a local protocol fixture with an ephemeral test key. It measures helper bytes, without timing or total network overhead. It cannot establish the owner's signature, production freshness, confidentiality or completeness. No private key is saved.

## Evidence

- [layouts.csv](layouts.csv) compares worst costs, exact uniform means and observed requests. [regimes.csv](regimes.csv) sweeps all 441 batch sizes at eight slot counts. The optimum can depend on the row.
- [verify.py](verify.py) checks 776,178 small partition and subset pairs, 4,042 constrained optima, 52,766 comparisons against the perfect-size formula and 4,608 tests for routine traffic. A second optimizer checks all batch sizes for the 64-slot public example.
- [manifest.txt](manifest.txt) is the public [snapshot at 74ebded4a494](https://github.com/edgaruribe369/ntt-conformance-results/blob/74ebded4a494abfbba4c314541b08f58bf57b048/math-notes-review/SHA256SUMS). The verifier checks the frozen bytes. Do not replace the fixture with the current collection manifest.
- Python builds the proof. [Node](verify.cjs) reconstructs it using a separate traversal. The offline replay checks the saved counts. Running the lab is necessary to repeat the cryptographic operations.
