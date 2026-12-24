# Defensive cryptography: four research extensions — 24 December 2026

**Edgar Uribe** · public research preprints (not peer-reviewed)

These studies build on the earlier research catalog while addressing distinct mathematical questions. Each includes a full proof-bearing paper, source, bibliography, original code, data provenance, reproducible experiments and a project-local citation record.

| Preprint | Research contribution and result | Reproducibility |
|---|---|---|
| [How Many Signing Trees Must Survive a Site Loss?](../hss-domains/HSS-Domains.pdf) | Exact balanced and compact heterogeneous HSS reserve planning under fault-domain losses. Same-contract modeled example: 20 vs 29 fresh upper signing positions. | [Project](../hss-domains/) · [BibTeX](cite/HSS-Domains.bib) · [RIS](cite/HSS-Domains.ris) |
| [Causal Key-Relay Reserves with Tree-Local Difference Certificates](../causal-relay/Causal-Relay.pdf) | Exact integer reserve planning for two fixed authorized QKD routes with shared observed histories. Rate-based experiments: median 3.384% and maximum 40.286% reserve reduction against blind policies. Constructed attenuation conditions yield larger modeled gains. | [Project](../causal-relay/) · [BibTeX](cite/Causal-Relay.bib) · [RIS](cite/Causal-Relay.ris) |
| [Safe Landmark Signals Under a Byte Budget](../landmark-signals/Landmark-Signals.pdf) | Exact timestamp and laminar-group coverage optimization for candidate MTC/TAI signaling. Public-statistics-informed modeled experiments and independent solver/encoding controls. | [Project](../landmark-signals/) · [BibTeX](cite/Landmark-Signals.bib) · [RIS](cite/Landmark-Signals.ris) |
| [The Privacy Cost of Selecting Post-Quantum Certificate Paths](../anchor-privacy/Anchor-Privacy.pdf) | Exact finite label-selection privacy/compatibility frontier from fractional covering, plus a distinct bound when eligibility outcomes are observable. Historical Node source-bundle data, hypothetical candidate restrictions, local ML-DSA/ECDSA certificate fixture. | [Project](../anchor-privacy/) · [BibTeX](cite/Anchor-Privacy.bib) · [RIS](cite/Anchor-Privacy.ris) |

The reserve savings, modeled traffic coverage and privacy-success probabilities are **not production performance measurements**. Signature and certificate fixture validation and encoding checks are local implementation controls. Model assumptions, prior art, limitations and dataset provenance are in the respective papers. Cite the paper and the repository commit/version used. No DOI or journal acceptance is claimed.

Original code is licensed under MIT; manuscript and third-party material are not automatically covered by that license.
