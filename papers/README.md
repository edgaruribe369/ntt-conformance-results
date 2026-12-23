# Edgar Uribe · Research papers

[Author profile](https://github.com/edgaruribe369) · [Release announcement](ANNOUNCEMENT.md) · [BibTeX](../research.bib) · [RIS](papers.ris) · [Machine-readable catalog](index.json)

## Can an encrypted stream conceal the order of signed objects?

[Hiding Object Order in TLS Record Streams](../inference-lab/record-order/paper/main.tex) studies invisible reply boundaries with the inventory held fixed. [Pooling Signed Replies Before TLS Fragmentation](../inference-lab/pooled-replies/paper/main.tex) studies private group sequences when the end of each block is visible. Both include controlled TLS 1.3 experiments using the same 113 public certificates. The first also replays 16 historical Sigstore root files.

[Public data and tests](../inference-lab/record-order/) · [Paired comparison](../inference-lab/pooled-replies/) · [Prior research](../inference-lab/PRIOR-ART.md)

## Can a signed response hide its group after traffic changes?

[Padding TLS Records Under Distribution Shift](../inference-lab/tls-padding/TLS-Padding.pdf) studies record sizes with ML-DSA-65 and Ed25519 signatures inside TLS 1.3. The paper proves a sharp limit on the distance between length distributions and tests a two-record padding rule. The heterogeneous ten-group replay saved 2.40% of record bytes against the optimal smaller-budget rule under the shared-change assumption.

[Cryptographic experiment](../inference-lab/tls-padding/) · [Version and advisory review](../inference-lab/tls-padding/ADVISORIES.md) · [BibTeX](cite/TLS-Padding.bib)

## What should a model release promise?

[Signed Agreement Profiles for Language Model Releases](../release-lab/paper/Signed-Agreement-Profiles.pdf) studies a release rule that a customer can set after evaluation. Ordinary bf16 merges met 99% overall next-token agreement for all 18 smaller model and adapter pairs. Only one met it on every text. The larger-adapter study asks how the choice of method changes with the threshold.

[Read the pilot guide](../release-lab/PILOT.md) · [Explore measured results offline](../release-lab/Explorer.html) · [Original eight-page version](https://github.com/edgaruribe369/ntt-conformance-results/blob/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/release-lab/paper/Signed-Agreement-Profiles.pdf)

## Papers by Edgar Uribe

22 December 2026 · 20 PDFs and two LaTeX manuscripts covering 21 studies. The transform brief is a shorter account of the full transform paper. The papers share some experiments, so comparisons repeated in later studies do not count as independent replications.

| Paper | Version and length | Project | Cite |
| --- | --- | --- | --- |
| [Hiding Object Order in TLS Record Streams](../inference-lab/record-order/paper/main.tex) | LaTeX · 15 pp. | [Applied cryptography](../inference-lab/record-order/) | [BibTeX](cite/Record-Order.bib) · [RIS](cite/Record-Order.ris) |
| [Pooling Signed Replies Before TLS Fragmentation](../inference-lab/pooled-replies/paper/main.tex) | LaTeX · 15 pp. | [Applied cryptography](../inference-lab/pooled-replies/) | [BibTeX](cite/Pooled-Replies.bib) · [RIS](cite/Pooled-Replies.ris) |
| [Padding TLS Records Under Distribution Shift](../inference-lab/tls-padding/TLS-Padding.pdf) | Working paper · 20 pp. | [Applied cryptography](../inference-lab/tls-padding/) | [BibTeX](cite/TLS-Padding.bib) · [RIS](cite/TLS-Padding.ris) |
| [Private Early Exits Across Many Groups](../inference-lab/multigroup-routing/Many-Groups.pdf) | Working paper · 22 pp. | [Inference privacy](../inference-lab/multigroup-routing/) | [BibTeX](cite/Many-Groups.bib) · [RIS](cite/Many-Groups.ris) |
| [When Can a Router Reuse Its References?](../inference-lab/reference-reuse/Reference-Reuse.pdf) | Working paper · 21 pp. | [Calibration and privacy](../inference-lab/reference-reuse/) | [BibTeX](cite/Reference-Reuse.bib) · [RIS](cite/Reference-Reuse.ris) |
| [Private Counts for Early-Exit Routers](../inference-lab/count-privacy/Count-Privacy.pdf) | Working paper · 17 pp. | [Inference privacy](../inference-lab/count-privacy/) | [BibTeX](cite/Count-Privacy.bib) · [RIS](cite/Count-Privacy.ris) |
| [Two Rounds to Route a Request](../inference-lab/two-round/Two-Rounds.pdf) | Working paper · 20 pp. | [Parallel algorithms](../inference-lab/two-round/) | [BibTeX](cite/Two-Rounds.bib) · [RIS](cite/Two-Rounds.ris) |
| [The Price of Causal Padding](../inference-lab/causal-padding/Causal-Padding.pdf) | Working paper · 17 pp. | [Statistical privacy](../inference-lab/causal-padding/) | [BibTeX](cite/Causal-Padding.bib) · [RIS](cite/Causal-Padding.ris) |
| [When One Tool Check Supports Both Answers](../inference-lab/shared-checks/Shared-Checks.pdf) | Working paper · 11 pp. | [Tool verification](../inference-lab/shared-checks/) | [BibTeX](cite/Shared-Checks.bib) · [RIS](cite/Shared-Checks.ris) |
| [Private Precision Menus](../inference-lab/precision-menus/Private-Menus.pdf) | Working paper · 16 pp. | [Precision and privacy](../inference-lab/precision-menus/) | [BibTeX](cite/Private-Menus.bib) · [RIS](cite/Private-Menus.ris) |
| [Privacy Across Two Disclosures](../public-disclosure/Two-Disclosures.pdf) | Working paper · 14 pp. | [Information theory](../public-disclosure/) | [BibTeX](cite/Two-Disclosures.bib) · [RIS](cite/Two-Disclosures.ris) |
| [The Cost of a Public Layout](../public-disclosure/Public-Layouts.pdf) | Working paper · 18 pp. | [Coding theory](../public-disclosure/) | [BibTeX](cite/Public-Layouts.bib) · [RIS](cite/Public-Layouts.ris) |
| [What the Proof Leaves Public](../public-disclosure/Proof-and-Metadata.pdf) | Working paper · 19 pp. | [Statistical privacy](../public-disclosure/) | [BibTeX](cite/Proof-and-Metadata.bib) · [RIS](cite/Proof-and-Metadata.ris) |
| [Signed Agreement Profiles for Language Model Releases](../release-lab/paper/Signed-Agreement-Profiles.pdf) | Working paper · Revision 2 · 10 pp. | [Model releases](../release-lab/) | [BibTeX](cite/Signed-Agreement-Profiles.bib) · [RIS](cite/Signed-Agreement-Profiles.ris) |
| [Which Paired Counts Must a Release Keep? Exact Decisions for Model Updates, Two-Hop TLS and Test Retries](../release-lab/decision-counts/Paired-Counts.pdf) | Working paper · 10 pp. | [Release policies](../release-lab/decision-counts/) | [BibTeX](cite/Paired-Counts.bib) · [RIS](cite/Paired-Counts.ris) |
| [How Many Bits Preserve the Experts? Exact Precision Allocation for Encrypted Router Releases](../private-router/paper/Private-Routers.pdf) | Working paper · 11 pp. | [Precision allocation](../private-router/) | [BibTeX](cite/Private-Routers.bib) · [RIS](cite/Private-Routers.ris) |
| [When the percentage is right and the connection is wrong](../studies/2026-12-22/TLS-Connection-Evidence.pdf) | Field study · 10 pp. | [Post-quantum TLS](../pq-migration-audit/) | [BibTeX](cite/TLS-Connection-Evidence.bib) · [RIS](cite/TLS-Connection-Evidence.ris) |
| [When Fewer Routing Changes Fail a Model Release](../trained-router/paper/Model-Release-Gates.pdf) | Working paper · 5 pp. | [Model releases](../trained-router/) | [BibTeX](cite/Model-Release-Gates.bib) · [RIS](cite/Model-Release-Gates.ris) |
| [Quantizing Expert Score Differences on a Shared Grid](../trained-router/paper/Contrast-Rounding.pdf) | Working paper · 6 pp. | [Quantization](../trained-router/) | [BibTeX](cite/Contrast-Rounding.bib) · [RIS](cite/Contrast-Rounding.ris) |
| [Where Reuse Saves Time in Cross-Implementation Tests of ML-KEM and ML-DSA Transforms](../ntt-transforms/paper/NTT-Conformance.pdf) | Review draft · Revision 3 · 29 pp. | [Implementation testing](../ntt-transforms/) | [BibTeX](cite/NTT-Conformance.bib) · [RIS](cite/NTT-Conformance.ris) |
| [What Makes a Faster Conformance Test for ML-KEM and ML-DSA Transforms?](../ntt-transforms/paper/NTT-Tool-Brief.pdf) | Companion brief · Review draft · 4 pp. | [Implementation testing](../ntt-transforms/) | [BibTeX](cite/NTT-Tool-Brief.bib) · [RIS](cite/NTT-Tool-Brief.ris) |
| [What four passing tests leave out](../studies/2026-12-22/Test-Report-Evidence.pdf) | Field study · 4 pp. | [Software testing](../test-report-quality/) | [BibTeX](cite/Test-Report-Evidence.bib) · [RIS](cite/Test-Report-Evidence.ris) |

These are author-posted research drafts. The transform papers describe a separate replication package and demonstration, which are outside this collection. No venue acceptance is implied. For a result, use the paper-specific record. To identify an exact copy, include its Git commit. Run `sha256sum -c papers/SHA256SUMS` from the public repository root to check the [PDF checksums](SHA256SUMS).

## Related research on language models

[Weight Lab](https://github.com/edgaruribe369/weight-lab) · [Fair Merge](https://github.com/edgaruribe369/fair-merge) · [Rounded Away](https://github.com/edgaruribe369/rounded-away) · [Birthday Test](https://github.com/edgaruribe369/birthday-test)

The original test-code licenses apply to code. The manuscripts are separate works by Edgar Uribe.
