# The Price of Late Notice in Stateful Post-Quantum Signing

**Edgar Uribe — 24 December 2026.** Research preprint.

[HSS-Notice.pdf](HSS-Notice.pdf) | [LaTeX source](paper/main.tex) | [Bibliography](paper/references.bib)

A new delayed-outage consumption model for distributed HSS. All initial provisioning occurs before early signing, then the compound outage occurs and is learned. The late schedule can adjust but early signatures cannot be reassigned. Our previous [HSS-Domains](https://github.com/edgaruribe369/ntt-conformance-results/blob/4cbc96a66bce3f8b650118187a9907e937b9461c/hss-domains/HSS-Domains.pdf) covers static reserves rather than this temporal consumption constraint.

- Exact pooled discrete holdback formula and minimum certification count.
- Any inclusionwise-minimal holdback uses at most `(f+1)(g+1)D` positions in the compound laminar model.
- Sharp asymptotic budget factor `2−1/((f+1)(g+1))` relative to an earlier-outage contract, with finite-budget correction. Assumes fresh equal-sized trees, unrestricted early jobs, laminar late scopes, and no caps or rate limits.
- Exact temporal reference MILPs for residuals, caps, authorization, deadlines, early rate limits.
- 630 flat exhaustive comparisons, 400 seeded compound direct-outage comparisons, 25 sharp-family checks, 100 small exhaustive temporal comparisons.
- 685 real public release-asset dates replayed under **hypothetical** HSS models. In 480 flat scenario cases the exact delayed solution saves 350 trees against a dedicated early pool; three scoped cases had one-tree delay premiums and one used six fewer. These are modeled capacities, not project signing observations or expected population effects.
- Local disposable Cisco HSS fixture verified 63 signatures and exact sequential position indices. Separate upper keys, no HSM, actual distributed root or production testing.

## Reproduce offline

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 used locally. No external services needed for planner/test/replay once dependencies are installed.

    python test.py
    python replay.py

The state control expects a locally built `demo` from [cisco/hash-sigs](https://github.com/cisco/hash-sigs/tree/77688282cbfc0070f5355efeae8d2ea2f57b9168).

    python check_state.py /absolute/path/to/demo

The reference source is not redistributed. No live systems or keys are used. The fixture creates and discards independent synthetic HSS keys. The planner is an offline reference, not a cryptographic state-management implementation. All late demands must fit audited available capacity, legitimate scope policy is external, and site/module outages model availability only.

Compare `test-results.txt`, `replay-results.txt`, `state-results.txt`, and both CSVs. `data/README.md` documents inputs. Output logs deliberately omit wall-clock timings. Build PDF with standard LaTeX packages: run `pdflatex main.tex` twice in paper/. The bibliography is embedded in the manuscript, with companion BibTeX supplied. Validate delivery with `sha256sum -c SHA256SUMS`.

MIT covers the original Python code only. The paper and third-party material or factual metadata have separate terms.
