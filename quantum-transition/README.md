# How Much Key Material Must a Link Hold?

[Edgar Uribe](https://github.com/edgaruribe369) · Working paper v2 · 23 December 2026

[Read v2](Quantum-Reserve.pdf) · [Source](paper/main.tex) · [BibTeX](../papers/cite/Quantum-Reserve.bib) · [RIS](../papers/cite/Quantum-Reserve.ris) · [Original paper](https://github.com/edgaruribe369/ntt-conformance-results/blob/b68458e13199e3c76ca3527b5d34a532c6c8f720/quantum-transition/Quantum-Reserve.pdf) · [Reproduce](REPLAY.md) · [Next studies](prospects/PROSPECTS.md)

How much can a reviewer establish about a quantum key distribution link if some records lose their ordering? The paper gives an exact reserve bound and finds the cheapest set of blocks for which order-sensitive summaries are needed.

**Cambridge field example.** A full day of 73,394 key-store counts showed a maximum peak-to-later-trough decline of 201 global keys. In groups of 64 changes, forgetting internal order raised the upper bound to 264. Keeping detailed summaries of exactly 186 of 1,147 blocks restored the observed bound. Each of those 186 was individually necessary. Count differences cannot identify unserved demand or gross traffic.

## What changed in v2

- Sections 14–16 explain why the tree cost more on short inputs. The [adaptive planner](adaptive.py) computes both summaries together, prunes dominated states and restarts with the exact tree if more than 32 states survive. A proof and a matching worst-case family explain the fallback.
- Sections 17–20 compare four plan-producing methods on 372 jobs from seven files across three studies. All minimum costs matched. Measured-input median speedups over the original reference range from 4.26× to 5.45×. Against the stronger fused control, the range is 1.48× to 2.32×. A deliberately wide synthetic case favors using the tree directly.
- Sections 21–22 bound demand uncertainty with different limits in each time interval. The [prospect studies](prospects/PROSPECTS.md) also test missing inventory observations and shared reports for several load profiles.

## Use the exact planner

From this folder with Python 3.12, each signed increment is demand minus usable supply, in consistent integer units. Supply and demand are netted within each slot. A block may have its original order or any permutation. Costs are nonnegative. The output is a minimum cost and one-based list of detailed blocks, or `None` when the limit cannot be met.

```python
from adaptive import choose_adaptive
from reserve import reserve

blocks = [[2, -2], [5], [-3, 3]]
cost, detailed = choose_adaptive(blocks, budget=5, prices=[2, 1, 4])
assert cost == 6 and detailed == [1, 3]
assert reserve(blocks, detailed) == 5
```

Supply replayable lists. Tied optima may give different valid plans. The benchmark times compute reporting plans on one machine. They do not measure key generation or live network throughput.

## Evidence and reproduction

[Input manifest](inputs.json) · [Plan checks](field_checks.json) · [Raw paired times](field_times.json) · [Cambridge certificate](cambridge.json) · [Stress cases](stress.json) · [Checksums](SHA256SUMS)

The three sources are [Horgan et al., IrelandQCI D4.2](https://doi.org/10.5281/zenodo.21792844), [Weiss, Czech railway testbed](https://doi.org/10.5281/zenodo.15873852) and [Dynes et al., Cambridge Quantum Network](https://doi.org/10.17863/CAM.44524), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We provide derived summaries and calculations. Download the original public data using the replay guide. No secret values are used.


## Terms and reproduction

The [MIT license](LICENSE) covers original test and analysis code. The paper and third-party material retain separate terms. Cite the version linked in the bibliographic record. Check local file integrity with `sha256sum -c SHA256SUMS`. To rebuild the manuscript, run `pdflatex main.tex` twice inside `paper/` with a standard TeX Live installation. PDF bytes can differ with the build environment.
