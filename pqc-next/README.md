# How Many Merkle Landmarks Must a Client Keep?

**Edgar Uribe — research preprint, December 24, 2026**

An offline optimizer for the landmark-relative certificate representation
in IETF Merkle Tree Certificates draft-09. It derives exact cover depth
and certifies a minimum active state budget and allocation count under
a finite issuance calendar, including a finite set of possible traces.

The PDF includes full mathematical proofs. This is a scheduling
contribution, not cryptanalysis, a new signature scheme, or a change
to the trust, consistency, cosigning, or expiry requirements of MTC.

## Reproduction (no network required)

From this directory, use Python 3.10+:

```sh
python3 tests.py
python3 depth_tests.py
python3 study.py
python3 robust.py
python3 witness.py
python3 lab.py
sha256sum -c SHA256SUMS
```

The cryptographic fixture requires OpenSSL 3.5+ built with ML-DSA.
The recorded run used OpenSSL 3.5.10; it signs explicitly synthetic
subtree transcripts rather than issuing standard MTC certificates.
Temporary test keys are not retained on normal termination.
The local fixture verifies 258 ML-DSA signatures and 1,388 Merkle
inclusion proofs. No live systems are contacted.

`data/source.tsv` contains public historical Let's Encrypt daily issuance
counts, not modern MTC traffic. All timing subdivisions, scaling,
certificate lifetimes, resulting schedules and state/latency metrics
are modeled. See [data provenance](data/README.md). The main modeled
scenario compares 20 vs. 16 active landmarks and 337 vs. 240
allocations; the optimized schedule uses more of the allowed
waiting time (mean 4.61 hours versus 3.00). Optimality is certified,
not inferred from a heuristic comparison.

- `plan.py`: exact-depth geometry, graph construction and solver, replay.
- `tests.py`, `depth_tests.py`: exhaustive and seeded comparison to
  subset oracles with independent direct evaluation.
- `study.py`: historical-shape deterministic workload replay.
- `robust.py`: exact common-calendar optimization across trace scenarios.
- `witness.py`: verifies the graph witnesses of the central experiment.
- `witness.json`: negative cycle for the 15-landmark cap, an admissible
  16-landmark schedule, and a shortest path lower-bounding allocation count.
- `lab.py`: local raw ML-DSA and SHA-256 proof fixture.

The logs record one run. ML-DSA keys and signatures are freshly generated
when the lab is run; tests are deterministic in their counts and
bounds, not in their cryptographic bytes. Benchmark scenarios use
perfect knowledge of their finite input and do not demonstrate online
availability or production deployment. The reference study uses the
2 December 2026 MTC draft, a work in progress that may change.

## Source and terms

Build the LaTeX paper with `pdflatex` twice from the `paper` directory
using a standard TeX installation including Latin Modern, AMS, geometry,
booktabs, hyperref, fancyhdr and xcolor.

MIT applies only to original code. The imported source data retains
its upstream license in the `data` directory. Paper and bibliographic
material are separate from the original-code license. See
[CITATION.cff](CITATION.cff) for attribution.
