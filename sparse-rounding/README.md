# Every Exchange Leaves a Trace

**Edgar Uribe · 24 December 2026 · Research preprint**

[Paper (PDF)](Sparse-Exchange.pdf) · [LaTeX source](paper/main.tex) · [BibTeX references](paper/references.bib) · [Citation](CITATION.cff)

A deterministic causal rounder for whole quantum key units under changing route authorization. Persistent half-open edge accounts give exact cut identities and strict integer reserve guarantees for saturating inventories. Theorems also characterize capacitated orientations and a sharp lower family. A single touched crossing pair needs zero extra opening stock and capacity under centered accounting. For pair-only support, pseudoforest orientations guarantee zero opening augmentation for connected induced route memberships.

### Results and scope

306 modeled contracts built from 341 published metropolitan rate averages and 627 QKD testbed samples; all integer feasibility witnesses passed exact replay. Mixed contracts: the cut-aware capacity certificate adds 2,080 units across cases/links versus 3,852 under a universal global-greedy certificate (46.0% lower). Pair-only orientation gives 458 versus 3,852 (88.1% lower), with zero opening allowance. The global greedy policy actually needs fewer additions than the cut-aware policy in mixed cases. The gains are **guarantee sizes**, not measured physical network performance, savings relative to optimal inventory, or cryptographic security. Independent finite tests and mathematical checks support the proofs, and do not substitute for outside peer review.

### Reproduce

Python 3.12, NumPy and SciPy 1.17.0 (MILP). All computations are local.

```sh
python -B study.py > replay-new.csv
python -B study.py replay-new.csv > summary-new.txt
diff -u replay.csv replay-new.csv
diff -u summary.txt summary-new.txt
python -B independent/pairwise_controls.py
python -B independent/release_controls.py
python -B independent/orientation_controls.py
(cd paper && pdflatex main && pdflatex main)
sha256sum -c SHA256SUMS
```

See [workload construction](WORKLOADS.md), [data provenance](data/README.md), [independent controls](independent/README.md), and detailed [replay](replay.csv). Fractional data and certificate calculations use exact rational arithmetic; the floating-point MILP supplies a candidate integer witness that is replayed exactly. The run was reproduced byte-for-byte independently on the same environment. No physical network, external hardware or live service was tested. An actual KMS must separately enforce authorization, key lifecycle, route availability, endpoint synchronization, authentication and trust policy.

MIT applies to original code only. The manuscript and source datasets retain separate terms; cite the research and upstream sources.
