# Exact decisions and metadata privacy in model systems

[Edgar Uribe](https://github.com/edgaruribe369) · 23 December 2026 · [Cite these working papers](CITATION.md) · [Research archive](https://github.com/edgaruribe369/ntt-conformance-results/archive/refs/heads/main.zip)

What can someone learn from the length of an encrypted reply? How much work can a harness avoid while preserving its answer? The eleven studies use distinct models and guarantees. Each project includes the full derivations and test programs.

| Paper | Main result | Practical limit |
| --- | --- | --- |
| [TLS Padding Beyond a Fixed Catalog](record-sizing/Record-Sizing.pdf) · [Tests](record-sizing/) | A 40% ceiling for all 15,939 frame lengths in the interval. The minimum worst expected overhead is 31.05%. | The guarantee costs extra bytes on both collections. All 1,480 order comparisons matched on one host. |
| [Hiding Object Order in TLS Record Streams](record-order/Record-Order.pdf) · [Tests](record-order/) | On 113 certificates, choosing a unit once per session lowered the worst expected overhead from 35.97% to 25.09% under a 40% ceiling. | Order only, with invisible boundaries. The separate mean-cost rule beat the grid on two of four chronological holdouts. |
| [Pooling Signed Replies Before TLS Fragmentation](pooled-replies/Pooled-Replies.pdf) · [Tests](pooled-replies/) | Exact optimal distribution in a two-size model. On 113 certificates, separating repacking from reduced padding changed the interpretation. | The new distribution saved nothing beyond repacking in the key-type split and 14.30 bytes per triple in the exploratory year split. |
| [Padding TLS Records Under Distribution Shift](tls-padding/TLS-Padding.pdf) · [Tests](tls-padding/) · [Advisories](tls-padding/ADVISORIES.md) | Sharp limits on record-length privacy with changing traffic. The signed ten-group replay saved 2.40% over the smaller-budget rule. | TLS 1.3 with ML-DSA-65 and Ed25519 on synthetic inputs. The equality proof assumes a common change in rates. |
| [Private Early Exits Across Many Groups](multigroup-routing/Many-Groups.pdf) · [Tests](multigroup-routing/) | Gives a threshold for the number of groups and solves two- and three-request blocks at a fixed total sample budget. | The three-request rule saved 8.83% of conditional evaluations in the primary replay. Fresh, matched references are essential. |
| [When Can a Router Reuse Its References?](reference-reuse/Reference-Reuse.pdf) · [Tests](reference-reuse/) | Explains why a fixed calibration table can fail on its second use and proves a strict expected improvement by processing three requests together. | Saved 0.11% of conditional evaluations in the primary replay. Two work levels and two groups per scenario. |
| [Private Counts for Early-Exit Routers](count-privacy/Count-Privacy.pdf) · [Tests](count-privacy/) | The cheapest way to equalize counts for one request, and a sharp bound on what separate thresholds miss for a pair. | Equalizing histograms cost 5.23% extra conditional evaluations in the base replay. The worker needs fresh samples. Only counts are visible. |
| [Private Precision Menus](precision-menus/Private-Menus.pdf) · [Tests](precision-menus/) | Converts a common privacy constraint into a selection problem and proves a logarithmic penalty for one restricted design. | Replays published data on five adapters. One fp16 version was within one extra failing passage of the best at every recorded cutoff. |
| [Two Rounds to Route a Request](two-round/Two-Rounds.pdf) · [Tests](two-round/) | Exact worst-case cost of two adaptive batches. Randomization can help even when a prefix is suboptimal. | An elementary root test gave the measured speedup on three small routers. The general controller was slower than vectorized scoring. |
| [The Price of Causal Padding](causal-padding/Causal-Padding.pdf) · [Tests](causal-padding/) | Exact cost and optimal ordering when one increment dominates. | 128 bytes saved at one permissive privacy budget, zero at a stricter one. The observer sees lengths only. |
| [When One Tool Check Supports Both Answers](shared-checks/Shared-Checks.pdf) · [Tests](shared-checks/) | Conditions for a matching test to be exact when weighted checklists share calls. | The main application saved two checks beyond identical-term cancellation across 51 decisions. |

## Reproduce the mathematical checks

Use Python 3.12.16 in a virtual environment. The dependency list records the reference environment. The first step installs the packages. The second runs thirty-seven offline programs and compares their JSON outputs to the archived results.

```sh
python3 -m pip install -r requirements.txt
python3 -B verify.py
```

The offline checks for the [interval proof and TLS replays](record-sizing/) use archived OpenSSL and Go measurements. For public signed objects start with the [pinned catalog and replay](record-order/README.md), then run the [paired pooling experiment](pooled-replies/README.md). See the [local TLS 1.3 experiment](tls-padding/README.md) for the additional signature and record tests. The reports do not contain keys, model weights or individual request texts. See [training and timing](two-round/README.md) for the additional CLINC150 experiment. See [prior work](PRIOR-ART.md) for distinctions and open questions.

## Read and build

Open a project's PDF or compile `main.tex` twice with pdfLaTeX inside its `paper` folder. For Record Order, run `python3 -B record-order/plot.py` first to draw its figure, or compile directly to use the numerical table. The earlier eight-study ZIP remains a historical snapshot. The linked repository download includes all eleven studies. `SHA256SUMS` covers the expanded research archive except the manifest itself. Run `sha256sum -c SHA256SUMS` in this directory before changing any files.

The [MIT license](LICENSE) applies to the original Python, Go and C++ code. Manuscripts, LaTeX and figures remain separate works by Edgar Uribe. Third-party materials retain their own terms. These working papers have no claim of journal acceptance, outside peer review or priority.
