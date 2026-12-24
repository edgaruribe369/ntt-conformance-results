# The Algebra of Readiness

**Edgar Uribe · December 24, 2026 · Research preprint v1.0**

[Paper (PDF)](paper/Algebra-of-Readiness.pdf) · [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [Citation](CITATION.cff)

This paper expresses admissible prerequisite ideals and remaining test obligations as a multiaffine polynomial. Its event-monomial GCD is an exactly computable forced core. The core and exit antichains determine the boundary for exact single-cut representation, with a vertex-cover conditioned solver beyond that boundary. Recent reported VP ≠ VNP separations motivate the study; our work is not an implication of those results, an attempt to resolve Boolean P vs NP, or a proof of cryptographic hardness/security. The positive upper bound follows established Boolean sum and factor elimination techniques.

## Evidence
- Independent finite proofs/checks for the exact forced core, coefficient specializations, graph-cut representation and obstruction witnesses. Monomial-ideal intersections produce minimal prerequisite supports with locally checkable maximal-event witnesses. Parametric closure bounds produce nested least gates only in the single-cut regime. Code evaluates the polynomial by sum-product without expanding all monomials.
- Reuses the **already measured** local OpenSSL 3.5.10 synthetic TLS baseline matrix from [Ready Between Releases](../migration-readiness), and 14 selected public dependency addresses. No new network activity or independent production deployments.
- Enumerated 7,727 legal phase vectors per axis (59,706,529 joint physical ideals); exact cut-cover and factor-elimination results agree with a separate stage-vector oracle. Complete evidence makes the model simple closure; modeled withholding exposes significantly more complicated structures. The deliberately constructed missing-evidence negative control reveals two pre-existing failing observations, forcing replanning. These are controlled policy classifications, not vulnerabilities.
- For a 50% modeled mask, 2,285,120 optimistic admissible gates have just 26 minimal generators (not an efficiency guarantee). Counts of alternative gates are exact under the model, never probabilities or empirical production performance. Costs, missingness and the public-graph TLS mapping are modeled, not measured.

## Reproduce
Run `sh test.sh` here with Python 3.10+ standard library. Includes pinned input snapshots in migration-readiness/ so no external data is fetched. See each experiment README for details. To build the PDF using TeX Live and BibTeX: `(cd paper && sh build.sh)`.

Original test code is MIT; prose and upstream metadata are not covered by that code license. The factual dependency metadata retains upstream attribution, and the original measured matrix is copied byte-identically from the earlier research. This is a public preprint, not accepted peer-reviewed research.
