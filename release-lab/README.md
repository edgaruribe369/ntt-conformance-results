# Signed agreement profiles for language model releases

Edgar Uribe · 22 December 2026 · Research pilot 0.2.0

**Which model update would you ship?** On one Qwen4 adapter, column-wise bf16 merging changed 276 token predictions versus 320 for ordinary bf16. At 99% minimum agreement per text, 44 texts fell short versus 42. At 96.5% the counts were five versus 16. A publisher can sign one distribution of outcomes and let different consumers check their own requirements.

[Ten-page working paper · Revision 2](paper/Signed-Agreement-Profiles.pdf) · [LaTeX source](paper/main.tex) · [Portable pilot](https://github.com/edgaruribe369/ntt-conformance-results/raw/refs/heads/main/release-lab/release-pilot.zip) · [Offline explorer](Explorer.html) · [Study design](PLAN.md)

## Which paired counts must a release keep?

The [companion working paper](decision-counts/Paired-Counts.pdf) connects paired model changes, two-hop TLS and retry histories. Given both score distributions, 101 extra counts recovered all common-threshold tables across 23 comparisons. Just 16 were needed for a zero-new-failures policy at 99%. [Proofs and 33 offline tests](decision-counts/)

## What changed in revision 2

Pages 8–9 ask which previously passing texts fall below the target after a change. Across the smaller adapters, **41 blocks newly fell below 99% and 143 recovered**. These are paired changes in agreement with a reference. The pairing uses source order and a shared reference statistic, since the source lacks stable text IDs.

**Correction, 22 December 2026.** Table 1 of the paper gave 179 and 57.7 blocks for random bf16 rounding in the gentle and strong rows. The right values are 118.7 and 118.0, as recorded in [analysis.json](analysis.json). No other number and no conclusion changes.

| Decision | Experiment | What to keep in mind |
| --- | --- | --- |
| Cap new misses on the same texts | [Paired assessment and tests](paired/) | The paired companion is unsigned. The original signed profile answers one-method questions. |
| Choose what to store | [Representation comparison](size-study/) | On these short blocks, ordered one-byte counts were smaller than the pilot JSON in 45 of 46 comparisons. |
| Reduce startup time | [Overlapped record checks](activation/) | A same-host follow-up measured a 1.72× paired speedup for eight 4 MiB records. Single-record loads were slower. |

The [original working paper](https://github.com/edgaruribe369/ntt-conformance-results/blob/6bd6dd19b322ffb4a3f87d244238f239ca64a47f/release-lab/paper/Signed-Agreement-Profiles.pdf) and the 0.2.0 ZIP remain available. Use this checkout for the later research supplements.

## Try it

Download the ZIP, extract it and open **Explorer.html** locally. It contains the recorded comparisons for 23 base and adapter combinations, with a slider for the agreement target. It runs offline. The code and measurements can also be used from a checkout of this repository.

The command line uses Python 3.12. From this directory in an isolated environment, install the pinned packages. The two commands below generate the same small illustrative counts and independent temporary signing keys. The first returns 0 and the second returns 1 because one example exceeds the allowed disagreement count.

~~~sh
python3 -m pip install -r requirements.txt
python3 -B release_gate.py demo --policy overall
python3 -B release_gate.py demo --policy every-example
~~~

Use [PILOT.md](PILOT.md) to evaluate a real local export, verify a signed summary and distinguish invalid inputs from an unmet requirement. The [transaction reader](session/) separately verifies and decrypts sets of model components. It needs the sibling [delivery package](../trained-router/delivery/). The ZIP includes both. The full trained-model replay needs the repository and private local checkpoints.

## Results from published models

The [source revision](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e/exam) contains all 18 small-model pairs and a separate five-adapter Qwen4-35B-A3B evaluation. This is an analysis of recorded per-text scores. No additional large-model inference was performed. For each method, the table counts blocks with less than 99% top-token agreement against the unrounded reference.

| Cohort | Blocks | Ordinary bf16 | Column-wise bf16 | Ordinary fp16 |
| --- | ---: | ---: | ---: | ---: |
| First 13 small-model pairs | 1,248 | 153 | 59 | 1 |
| Five additions | 480 | 78 | 70 | 5 |
| All 18 small-model pairs | 1,728 | 231 | 129 | 6 |
| Qwen4, separately | 260 | 182 | 176 | 115 |

- All 18 ordinary bf16 exports cleared 99% overall. Only one cleared it on every text. The five additions were all strong updates. The column-wise method improved three, tied one and lost one. It missed our four-of-five criterion. At 98%, the method actually increased below-target blocks on those additions from seven to nine.
- Across all integer parts-per-million cutoffs on the 18 pairs, the column-wise method never had more below-target blocks and sometimes had fewer on 14 pairs. Ordinary bf16 dominated on one. Three comparisons reversed with the cutoff. On Qwen4, four comparisons reversed and one tied throughout. See [the full analysis](analysis.json) and [cohort reader](cohorts.py).
- The two corpora differ. Do not pool them or count repeated texts as independent samples. Nearest fp16 is a strong control wherever its numeric range is suitable. The only gentle Qwen4 adapter meeting the original KL improvement goal has near-zero and some negative estimated KL values, which limit interpretation.

## New local experiments

The [trained replay](trained-replay.json) compared two six-bit routers with their own FP32 references over 12 seeds. Out of 196,608 positions, the optimized method changed 841 predictions versus 1,222. Each got exactly 77,926 characters right. Signed profiles record agreement. Correctness was analyzed separately using ground truth.

| Component | Measured outcome | Limit |
| --- | --- | --- |
| [Parallel checker](challenge.py) | 1 GiB of paired predictions, 1.49 s median vs 1.85 s for memory mapping. Median paired speedup 1.26×. All 12 large trials favored the worker. | One additional hash worker, warm synthetic files, same host. No inference timed. |
| [Signed profile](release_gate.py) | 4,421 bytes on the largest fixture. It represents 132,096 examples with only 19 distinct length and mismatch combinations. | Repetitive fixture. Large numbers of unique lengths can eliminate the size advantage. |
| [Encrypted component reader](session/) | 1.45× median paired speedup for eight 1 MiB records against repeated manifest checks. | No reliable benefit for one record. An existing single-pass loader may already have this optimization. |

The [initial benchmark](timing.json), [1 GiB run](stress.json), [challenge](challenge.json) and [repeat](challenge-repeat.json) include raw samples. The challenge was added after the first comparison. It ran each of the six possible orders for serial, extra-worker and mapped scans twice across two processes. Ratios are medians of within-trial ratios. Total input is the combined byte length of both streams. CPU scheduling and cache state were uncontrolled. These are engineering results on one shared Linux x86-64 CPU host.

## Reproduce

~~~sh
python3 -B -m unittest discover -v
(cd independent && python3 -B -m unittest discover -v)
(cd session && python3 -B -m unittest discover -v)
(cd ../trained-router && python3 -B -m unittest discover -v)
python3 -B benchmark.py > local-timings.json
python3 -B challenge.py > local-challenge.json
~~~

The 1 GiB cases are optional and require more than 1 GiB of available disk and memory. Use `python3 -B benchmark.py --blocks 1024 --pairs 6` and run `python3 -B challenge.py --blocks 64 1024` twice. These commands generate new local synthetic data in temporary directories. No data are sent to a service. The first timing study used the original serial path before adding an optional worker and stricter schema limits.

Use a separate checkout of [Fair Merge at e53bcd4](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e) to run `python3 -B cohorts.py /path/to/fair-merge > local-cohorts.json`. The script verifies [24 source hashes](published-sha256.json) and uses the [five additional paths](additional.json). The original 13 reports matched their earlier digests. Randomized bf16 counts are averaged after applying the threshold to each seed. The larger-model study has one randomized arm.

For the local character-model replay, first train the fresh seeds per [trained-router](../trained-router/), then run `OPENBLAS_NUM_THREADS=1 python3 -B trained_replay.py /path/to/input.txt /path/to/fresh > local-replay.json`. All archived counts are checked. The comparison uses fixed contexts and one corpus shared across seeds. Compile the self-contained [paper source](paper/main.tex) twice with pdfLaTeX.

## Attribution and scope

Original software and instructions are [MIT licensed](LICENSE). The manuscript is a separate work © 2026 Edgar Uribe. Fair Merge source measurements © 2026 Edgar Uribe, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [original notice](https://github.com/edgaruribe369/fair-merge/blob/e53bcd42782d0595d01eac2cd629a3789c4d347e/NOTICE). Added per-method frequency tables, threshold comparisons, cohort summaries and interactive charts. [Citation index](../research.bib).

This pilot uses existing cryptographic libraries and a project-specific receipt format. Performance is measured against named local implementations. It makes no claim of a new cryptographic primitive, independent hardware replication, formal certification or production adoption.
