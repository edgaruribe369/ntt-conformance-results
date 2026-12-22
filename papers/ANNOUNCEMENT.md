# All 18 model updates met 99% agreement. Only one met it on every text.

Edgar Uribe · 22 December 2026 · Research pilot 0.2.0

When a model team promises 99% agreement with an earlier version, does that promise cover all predictions pooled together or each text individually?

The [recorded adapter evaluations](https://github.com/edgaruribe369/ntt-conformance-results/blob/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/release-lab/analysis.json) give two different answers. All 18 small-model exports using ordinary bf16 merging met the pooled target. Across the same evaluations, **231 of 1,728 text blocks fell below 99%**. Only one export cleared the target on every block.

In a separate Qwen4 study, the preferred merge method depended on the target. On the habnix adapter, column-wise merging changed fewer next-token predictions overall, 276 versus 320. Here is how many of the 52 texts fell short.

| Agreement required per text | Ordinary bf16 | Column-wise bf16 |
| --- | ---: | ---: |
| 96.5% | 16 | **5** |
| 99% | **42** | 44 |

The [offline pilot](https://github.com/edgaruribe369/ntt-conformance-results/raw/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/release-lab/release-pilot.zip) lets a publisher sign one summary with Ed25519 and ML-DSA-65. Each recipient can check a different threshold against that same summary. A signature identifies who approved the reported counts. Agreement measures how often predictions match a reference. Assess task accuracy separately.

**Try it.** Extract the ZIP and open `release-lab/Explorer.html`. Select the habnix adapter and move the threshold from 96.5% to 99%. The explorer uses recorded results and runs offline. For a local export, follow the [pilot guide](https://github.com/edgaruribe369/ntt-conformance-results/blob/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/release-lab/PILOT.md).

### Decision rules for the same texts

[Revision 2, pages 8–9](../release-lab/paper/Signed-Agreement-Profiles.pdf) follows the same text blocks through both merges. The smaller-model cohort went from 231 below target to 129. It had 143 recoveries and 41 new misses. Matching relied on source order and a common reference statistic. The paired analysis is separate from the signed pilot.

A new paper, [Which Paired Counts Must a Release Keep?](../release-lab/decision-counts/Paired-Counts.pdf), asks which extra counts suffice to reconstruct the result. The [offline kit](../release-lab/decision-counts/) includes 33 tests and reproduces five reports covering model updates, two-hop TLS and test retries.

### Original working papers

- [Signed Agreement Profiles for Language Model Releases](https://github.com/edgaruribe369/ntt-conformance-results/blob/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/release-lab/paper/Signed-Agreement-Profiles.pdf)
- [When Fewer Routing Changes Fail a Model Release](https://github.com/edgaruribe369/ntt-conformance-results/blob/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/trained-router/paper/Model-Release-Gates.pdf)
- [Quantizing Expert Score Differences on a Shared Grid](https://github.com/edgaruribe369/ntt-conformance-results/blob/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/trained-router/paper/Contrast-Rounding.pdf)

The adapter results reuse existing measurements. The router experiments use small trained character models. These are working papers and a research pilot for evaluating releases alongside existing checks.
