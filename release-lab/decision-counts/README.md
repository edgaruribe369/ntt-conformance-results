# Which Paired Counts Must a Release Keep?

**Edgar Uribe** · 22 December 2026 · Working paper

[Read the ten-page paper](Paired-Counts.pdf) · [LaTeX](main.tex) · [Download the offline tests](https://github.com/edgaruribe369/ntt-conformance-results/raw/refs/heads/main/release-lab/decision-counts/convergence-kit.zip) · [Build from a checkout](../artifact/)

Two versions of a model can each miss the target on 13 of the same 96 texts, yet nine texts can newly fail. A proxy can report the same coverage percentages on each hop as another proxy and still protect fewer requests across both. These examples ask which decisions survive when a team keeps only totals.

## Start with the decision

| What the consumer needs | Extra counts across 23 adapter comparisons | Reproduce |
| --- | ---: | --- |
| All transition tables at every common cutoff | 101 | [Coordinate selection](../checkpoints/) and [proof](../checkpoints/proof.md) |
| Whether any text newly fails at 99% | 16 | [Policy list](../policies/) |
| Zero, one and two allowed new failures on a 51-point grid | 88 | [Minimum witnesses](../policies/proof.md) |

Counts assume both marginal histograms are already available. The guarantees hold for the specified queries on a fixed, paired roster. They do not identify named texts, guarantee privacy, minimize bytes, or establish model accuracy.

[Compare actual byte layouts](../intersection/) · [Replay TLS and retry workloads](../joined/) · [Inspect input alignment](../paired/) · [Related signed release pilot](../)

## Run the checks

Extract the ZIP and run `python3 -B verify.py` inside `convergence-kit` with Python 3.10 or newer. The kit uses the standard library and checks 34 file hashes, runs 33 tests and reproduces five JSON reports. The ZIP SHA-256 is `c0c56a5b6f16a790d4bb2854e602ac0cba18b9b3dacbaa65fc562852041f060a`.

The study uses existing observations and new mathematical analysis. Rows were matched by source order and checked against a common reference statistic. The adapter records lack explicit text identifiers. The TLS workloads and retries are controlled examples. The additional summaries are unsigned.

Original code uses the MIT license. See [data sources and separate terms](../artifact/KIT.md). The paper is a separate work by Edgar Uribe.
