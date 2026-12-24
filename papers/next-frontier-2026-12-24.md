# Mathematical advances in defensive cryptography — 24 December 2026

**Edgar Uribe** · public research preprints (not peer-reviewed)

Four extensions of the earlier [deep-frontier papers](deep-frontier-2026-12-24.md), with full proofs, independently reproduced controls, source, attribution, local tests, and citation records.

| Preprint | Contribution and evidence | Reproduce / cite |
|---|---|---|
| [Before the First Receipt: Exact Viability Envelopes for Quantum Key Relay](../qkd-viability/Viability-Envelopes.pdf) | Quadratic backward stock viability and fast cached initial stock queries for two authorized routes. Two local CPU-time benchmark runs; at 1,024 full-visibility leaves, 4.56–7.22× feasibility-core speedup and 3.87–4.27× compilation-plus-decision speedup over the generic prior reference. Not universal. Measured-rate-inspired scenarios are models. | [Project](../qkd-viability/) · [BibTeX](cite/Viability-Envelopes.bib) · [RIS](cite/Viability-Envelopes.ris) |
| [One Privacy Budget for Many Certificate Decisions](../batch-privacy/Batch-Privacy.pdf) | Exact joint budgeted compatibility frontier and weighted Hölder bound for all conditionally independent private selection channels. Eight modeled decisions achieve 8/9 versus an independent upper bound near 0.095684. Label-only, fixed already-linked batch and fixed policy; not full TLS privacy. Local 36 certificate decisions. | [Project](../batch-privacy/) · [BibTeX](cite/Batch-Privacy.bib) · [RIS](cite/Batch-Privacy.ris) |
| [The Price of Late Notice in Stateful Post-Quantum Signing](../hss-delay/HSS-Notice.pdf) | Exact irreversible holdback and compound-loss reserve theorem, with sharp asymptotic factor 2−1/[(f+1)(g+1)] under stated assumptions. Public release asset metadata modeled and 63 local HSS signatures verified. | [Project](../hss-delay/) · [BibTeX](cite/HSS-Notice.bib) · [RIS](cite/HSS-Notice.ris) |
| [Causal Landmark Refresh Under Bounded Outages](../landmark-refresh/Landmark-Refresh.pdf) | Exact expiry-aware schedule and causal feasibility for ordered receipt windows. Headline modeled cache 3,208 vs 4,124 same-contract eager slots (22.21% fewer), verified interval witness and 162 verified local ML-DSA-44 signatures and 162 subtree checks in a synthetic fixture. | [Project](../landmark-refresh/) · [BibTeX](cite/Landmark-Refresh.bib) · [RIS](cite/Landmark-Refresh.ris) |

The speedups are controlled local CPU timing comparisons, not production QKD throughput. Other resource or probability improvements are modeled, not measurements of deployed systems. Local cryptographic fixture validation is separately identified. The models and references are documented in the papers and datasets; no peer-reviewed acceptance, universal superiority, or priority is claimed. Cite the version/commit used. No DOI has been assigned.

MIT applies only to original code. Source datasets and manuscripts retain their applicable terms and attribution.
