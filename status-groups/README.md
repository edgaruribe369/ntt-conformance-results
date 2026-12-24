# When Revocation Changes the Best OCSP Grouping

Edgar Uribe · Working paper · 24 December 2026

[Preprint](Status-Groups.pdf) · [LaTeX source with bibliography](paper/main.tex) · [BibTeX](../papers/cite/Status-Groups.bib) · [RIS](../papers/cite/Status-Groups.ris)

A 24-entry ML-DSA-87 response measured **8,184 bytes** when all entries were good. It measured **8,201 bytes** with one revoked entry. With an illustrative 8 KiB object ceiling and a fixed partition, covering 512 certificates takes 22 signatures in the first case and 23 to accommodate any one revocation. A real responder must use its actual client and transport limits.

## Scope

[The July 2026 high-volume profile](https://www.rfc-editor.org/rfc/rfc9919.html#section-3.2.1) favors one status per response. This study concerns justified pre-generation in a managed, compatible population. A shared object reveals other serial numbers and status information. Use only within an approved disclosure domain. The tests use generated credentials and never contact a responder. The paper measures DER sizes. Request counts and stress scenarios are synthetic. No browser acceptance, operational savings or timing claims are made.

## Reproduce offline

Use Python 3.10 or newer with assertions enabled. Run from this directory. The reference environment was Python 3.12.16 on Linux.

```sh
python -B verify_bands.py
python -B verify_stress.py
python -B planner.py
```

These commands require only the standard library and the checked-in [measurements](sizes.csv). Compare with [verification results](checks.txt) and [planning results](plans.txt). The size calculation and the physical generation experiment are separated so the arithmetic checks can run without a cryptographic library.

To regenerate all 626 signed objects use the OpenSSL 3.5.10 CLI and Python cryptography 50.0.0 (reference backend OpenSSL 4.0.1). Use a writable working directory on a local machine. The script creates temporary unencrypted test keys, issues test leaves, signs responses and removes temporary credentials on normal exit. Do not supply production keys or commit any leftover temporary directory after interruption.

```sh
python -B measure.py > regenerated.csv
diff -u sizes.csv regenerated.csv
```

The keys, signatures and timestamps change. The counts, sizes and predicted sizes should agree under the specified versions and encoding choices.

## Use the arithmetic planner

```python
from bands import solve
from measure import size
from planner import plan

weights = [10000 // j for j in range(1, 101)]
sizes = [size("ML-DSA-44", k) for k in range(1, 13)]
print(solve(weights, 10, sizes))
lower, upper, groups, shapes = plan(weights, 10, 12, 8)
print(lower, upper, shapes)
```

The example fixes ten signatures and at most twelve entries per group. The nominal solver returns total bytes and group sizes in descending demand order. The stress planner returns bounds, groups of counts and the number of shapes examined. Its example bounds meet at 185,436,621 bytes over all modeled deliveries with up to eight changes. If the bounds differ, the returned assignment is feasible and optimality is unresolved. Counts are proxies for identity labels. Equal counts are interchangeable under the model.

The stress method enumerates size combinations and can be expensive. It assumes additive record growth, fixed counts and equal initial entry lengths. Select a safe size cap before calling either solver. Keep groups inside a compatible disclosure domain. To rebuild the paper run `pdflatex -halt-on-error main.tex` twice in `paper/` with Latin Modern and the listed packages.

## Attribution

The [MIT license](LICENSE) applies only to the original Python code. The manuscript and its source are reserved to Edgar Uribe. Referenced works and external software retain their own terms. The paper identifies the matrix search and balancing algorithms used.
