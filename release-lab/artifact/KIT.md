# Convergence study · Local replay

Edgar Uribe

Run `python3 -B verify.py` from the extracted directory with Python 3.10 or later. The command checks the files against `SHA256SUMS`, runs every included test suite and compares five regenerated JSON reports against the saved versions. No downloads or additional packages are required. A matching hash detects changed bytes relative to this manifest. Trust the source of the kit before running code.

| Directory | Question |
| --- | --- |
| [paired](../paired/) | How many previously passing examples fall below an agreement threshold? |
| [intersection](../intersection/) | What can three distributions preserve at a shared threshold? |
| [checkpoints](../checkpoints/) | Which joint counts recover every common-threshold transition? |
| [policies](../policies/) | What smaller set can settle a declared list of decisions? |
| [joined](../joined/) | How do aligned counts change decisions on TLS requests and retry reports? |

This kit replays recorded observations. It performs no inference, TLS connections or production audits. Rebuilding the original paired input requires the separate [source checkout](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e) and the [full research repository](https://github.com/edgaruribe369/ntt-conformance-results/tree/main/release-lab).

## Sources and terms

Original code © 2026 Edgar Uribe, [MIT](LICENSE). Derived model counts summarize the [Fair Merge measurements](https://github.com/edgaruribe369/fair-merge/blob/e53bcd42782d0595d01eac2cd629a3789c4d347e/NOTICE) © 2026 Edgar Uribe under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The supplements group paired observations, evaluate cutoffs and calculate storage and checkpoint counts.

Three archived fixtures by Edgar Uribe come from the [published study](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/README.md#cite-these-results). The study reserves separate terms for measurements, notes and result tables. Its MIT grant covers original test code only. This local build confers no additional rights to redistribute those materials.

- [Pooled TLS requests](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/pool-study/observed.csv)
- [Fresh TLS requests](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/hops-study/observed.json)
- [Retry reports](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/retry-study/holdout/cases.json)
