# Safe Landmark Signals Under a Byte Budget

Edgar Uribe — research preprint, 24 December 2026.

Read the paper [Landmark-Signals.pdf](Landmark-Signals.pdf).

We derive a complete-metadata/missing-landmark cutoff for robust relative
certificate inventory support under timestamped trust-anchor groups from
MTC draft-09 §8.2.2, and solve maximum weighted coverage over a pre-agreed
laminar group catalog subject to actual TrustAnchorID encoded byte costs.
The exact tree recurrence retains standalone certificate signaling and
counts each eligible current landmark once. A 128-CA constructive instance
gives 64 versus 1 unit of relative-certificate coverage at 17 payload
bytes compared to a root+singleton-only catalog. In 480 modeled workloads
based on four public issuer-marginal distributions, the full hierarchy
at 20 ID payload bytes covers 52.403% vs 37.903% of current cohort weight
with branch-correlated staleness, and 70.994% vs 39.603% in isolated staleness,
compared with an exact root+leaf optimizer. Greedy is nearly optimal on
these modeled workloads. The measurements concern reproduced local tests
and OpenSSL OID encoding; all negotiation weights, receipts and
hierarchies are modeled, not traffic from production MTC deployments.

## Reproduction

Use Python 3.12; for independent oracle tests install NumPy 2.3.5 and
SciPy 1.17.0 from your normal package source. The planner and replay
themselves require only Python's standard library. OpenSSL 3.5.10
was used for the independent ASN.1 check.

Run from the project directory:

    python -B tests.py
    python -B wire_check.py
    python -B study.py
    python -B study_oracles.py
    python -B check_witness.py
    sha256sum -c SHA256SUMS

The study writes deterministic results.csv and witness.json.
The test and study outputs included here are direct local run logs.
On a typical machine a replay may take tens of seconds.
Compile paper/main.tex twice using standard TeX Live (article, Latin
Modern, amsmath, amsthm, booktabs, geometry, xcolor, fancyhdr, hyperref).

## Files

- signals.py — exact hierarchy planner, canonical candidates, byte encoder,
  cutoff, witness evaluation.
- oracle.py — independent explicit set-enumeration and integer-programming
  reference.
- tests.py — 800 small test instances, 19,200 frontier cells, full-tick OID
  price boundaries, 6,972 direct horizon/expiry checks and 432 independent
  MILP objectives.
- study.py and results.csv — deterministic scenario generators, exact
  restricted baselines, greedy and full hierarchy, all 2,880 budget rows.
- study_oracles.py — 100 event-sweep equivalence checks and 48 independent
  workload MILP objectives.
- wire_check.py — 256 OpenSSL DER cross-checks of encoded contents.
- witness.json and check_witness.py — concrete 29-byte selected advertisement,
  expanded cutoffs and complete frontier; verifier recounts bytes and
  modeled weight.
- data/README.md — data provenance, weights, terms and modeling caveats.
- paper/main.tex and references.bib — full paper source and bibliography.

## Scope

The program is an offline planner. It accepts trust-policy, completeness
and subtree holdings as verified inputs; it does not establish those
facts or validate MTC certificates. No live service is probed, no keys
are created, and no trust or cryptographic policy is weakened. The group
catalog, version and tick grid must be pre-agreed. Use conservative
expiry and completeness horizons, and recompute on trust/state changes.
The examples use a documentation enterprise number and MUST NOT be
deployed as real group identifiers. The planner is conditional on allowed
privacy/signaling policies; no privacy improvement is claimed.

MIT covers the original source code only. Source observations,
manuscript and upstream materials are separate. See the data provenance
and CITATION.cff.
