# Causal Landmark Refresh Under Bounded Outages

**Edgar Uribe — research preprint, 24 December 2026**

[Read the full paper](Landmark-Refresh.pdf). Exact expiry-aware prefetch for Merkle Tree Certificate state, motivated by IETF MTC draft-09 and the recent Landmark Distribution Point draft-00. For known capacity, a reverse greedy schedule minimizes the resident-receipt count at every tick even with crossing windows. For agreeable release/deadline orders and deterministic calendars, the paper proves a causal viability recurrence and no-clairvoyance-gap theorem under finite-state capacity uncertainty. An explicit counterexample separates arbitrary windows. With up to `f` full blackout slots, an exact `O(T(f+1))` reserve algorithm yields a memory bound and an independently checkable violating interval.

The 576 modeled configurations combine public historical daily issuance shape with modern public issuer weight and scale anchors. 416 are bandwidth-feasible; 396 of those use strictly fewer peak receipt slots than eager collection, with 3.63% median and 27.87% maximum reduction. Under the selected 29,904-receipt, 1,392-hour, seven-blackout, 48-hour lag and 168-hour retention contract, exact robust memory is 3,208 vs 4,124 eager slots, 22.21% fewer. This compares identical freshness/retention contracts; it is not a measured TLS or deployment improvement. A longer lag trades freshness for memory. Quantization and hypothetical service contracts are described in [data provenance](data/README.md).

## Reproduce offline

With Python 3.12.16, NumPy and SciPy 1.17.0 (assignment MILP controls), and cryptography 50.0.0 (optional signature fixture):

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python -B tests.py
python -B study.py
python -B verify_witness.py
python -B fixture.py
```

- `refresh.py`: arbitrary-window known-path reference, causal interval algorithm, exact blackout reserve, identity-level schedule auditor.
- `tests.py` and `tests.txt`: 3,000 arbitrary-window enumeration cases, 50 assignment MILPs, 1,700 bounded-blackout and 600 correlated finite-state cases, independent mask-level causal oracle and explicit path enumeration.
- `study.py`, `results.csv`, `study.txt`: 576 historical-shape modeled rows; rewrites the CSV and witness file.
- `witness.json`, `verify_witness.py`, `witness_check.txt`: independent scan of 970,920 intervals and replay count certificates for the selected case.
- `fixture.py`, `fixture.txt`: verifies 162 local ML-DSA-44 signatures and 162 subtree checks (including empty subtrees) for synthetic logs and receipts. Actual raw synthetic packet sizes vary; the 144-byte packed model records exclude runtime overhead. Keys are disposable in-memory test data. The synthetic checkpoint and receipt are not MTC or LDP wire formats.
- `paper/main.tex`, `paper/references.bib`: proofs and bibliography; compile with `pdflatex` twice from `paper` with standard Latin Modern, AMS, geometry, booktabs, hyperref, xcolor, fancyhdr.

The optimizer assumes a trusted complete finite receipt calendar, at-most blackout contract, observable service events before acquisition, and no pre-deadline/retention eviction. Causal guarantees require agreeable release/deadline ordering. It does not establish that an MTC landmark is actually valid or a trust signal safe. Maintain independent cosigner/consistency checks, trust-policy and expiry constraints; if inputs change, recompute or use a separately valid fallback. No live endpoint was contacted.

MIT applies only to original code; the historical issuance source retains MPL-2.0 terms, numerical source observations retain their provenance, and the paper is outside the code license. Cite via `CITATION.cff`.
