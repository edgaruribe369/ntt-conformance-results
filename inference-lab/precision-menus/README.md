# Private Precision Menus

[Edgar Uribe](https://github.com/edgaruribe369) · 22 December 2026 · [Working paper](Private-Menus.pdf) · [Full proofs](paper/main.tex) · [Code and data](#verify-offline)

Imagine a service that prepares a few versions of an adapter before the user picks a quality threshold. An observer can see which **methods** are available. The service would like this list to reveal little about which adapter was requested. It will make the final selection privately. How many methods must it offer?

Here a menu names versions of **one** adapter. It does not contain the model weights. The observer sees the version labels alone. The calculations do not protect the weight files, the chosen method after selection, timing, repeated requests or the service's answers.

## Read the data

[Turn It Up, Then Round](https://github.com/edgaruribe369/fair-merge/blob/9506c99cb05350da55eaccd8a80725576a0a567e/paper/Turn-It-Up-Then-Round.pdf) compared merged Qwen4-35B-A3B models to the unrounded update. We use its five adapter evaluations. The 52 passages, each covering 240 positions, are reused throughout. We did not retrain these models. Our [input histograms](histogram.json) retain only how often each top-1 disagreement count occurred. They do not retain passage order or pairings.

- **U** denotes the usual bf16 merge.
- **C** denotes stochastic bf16 rounding, using the recorded run.
- **L** denotes the column-scaled bf16 merge called `loud` in the experiment.
- **F** denotes the usual fp16 merge.

A passage fails when the disagreement count exceeds the allowed integer threshold from 0 to 240. At a threshold, a version qualifies when its number of failing passages is within the stated slack of the smallest failure count in the available method family. A valid menu must include a qualifying version at every threshold. The version selected can change with the threshold. All ties qualify.

The [frontiers](frontier.json) encode inclusive ranges of thresholds with identical qualifying sets in source adapter order. Each record also gives inclusion-minimal valid menus. A string such as `CL` denotes one menu containing both methods. Qualifying sets and menus use the letter order above.

## What changed when fp16 was allowed?

For each adapter let its menu law have total variation distance at most ε from a common distribution. At ε = 0, every adapter must use the same menu law. At ε = 1, the constraint is vacuous. The objective is the mean menu size over five equally weighted adapters.

| Allowed methods | Extra failing passages allowed | Minimum mean at ε = 0 | At ε = 1/2 | At ε = 1 |
| --- | ---: | ---: | ---: | ---: |
| U C L | 0 | 3 | 5/2 | 12/5 |
| U C L | 1 | 3 | 11/5 | 2 |
| U C L | 2 | 3 | 9/5 | 8/5 |
| U C L F | 0 | 2 | 6/5 | 6/5 |
| U C L F | 1 | 1 | 1 | 1 |

With all four methods, F alone qualifies at every threshold on four adapters when slack is zero. On the fifth, either CF or LF suffices. Allowing one extra failing passage brings F alone within range on every adapter at every threshold. With only the three bf16 variants, the first common singleton appears at seven extra passages. That comparison uses different best-method references in the two families.

These are retrospective decisions on the measured passages. The guarantee is relative to the comparison family, metric and recorded sample. It does not establish model quality on new inputs, identical tokens across methods or a proportional memory or latency saving.

## Verify offline

Run from this directory with Python 3.12. The first command uses only the standard library and requires no network access.

```sh
python3 -B verify.py
```

The checker independently rebuilds eligibility and menu feasibility using cumulative counts. It reconstructs actual conditional menu laws and verifies the privacy and cost constraints at both ends of every segment using fractions. Dual prices give an equal lower bound throughout each segment. Mixing adjacent endpoint laws yields the matching upper bound for intermediate budgets. Feasibility is preserved by convexity of total variation.

The following commands also need NumPy and SciPy. The original run used 2.3.5 and 1.17.0 respectively.

```sh
python3 -B verify.py --lp | cmp - checks.json
python3 -B menu.py > rebuilt.json
```

The optional direct optimization keeps all adapter laws, the simulator and absolute difference variables. It compares the 64 distinct setting and budget pairs at knots and segment midpoints to tolerance 1e-8. The checks count repeated uses of the same inputs. The reduced solver in [menu.py](menu.py) produces a new certificate. Valid optima can use different simulator or price vectors across solver versions. To check a regenerated certificate, use a separate copy of this folder and replace its `frontier.json` with the rebuilt JSON before running the checker.

In a price vector, the first five entries correspond to adapter feasibility constraints in histogram order. The rest are grouped by adapter, then increasing menu size from that adapter's minimum through one less than the number of available methods. Each prices the constraint on the mass of feasible menus at or below that size. Each segment's mean value equals its intercept plus ε times its slope. Only the first slack with a universal singleton is reported for each family because greater slack cannot lower the cost below one.

## Check the portfolio theorems

[geometry.py](geometry.py) enumerates all pairs of menus on universes up to eight methods, tests the exact systematic rounding probabilities and cross-checks portfolio interpolation against the direct privacy program. The [saved geometry results](geometry-results.json) include the table in Section 11. The figure script uses the archived frontier, regenerating the PDF figure in the paper folder.

```sh
python3 -B geometry.py | cmp - geometry-results.json
python3 -B plot.py
```

## Rebuild the aggregate fixture

The [extractor](extract.py) uses only the standard library. The first command downloads one public, pinned JSON object, rejects redirects and verifies its length and SHA-256 digest. The second alternative accepts an existing copy of that same object.

```sh
python3 -B extract.py | cmp - histogram.json
python3 -B extract.py /path/to/results.json | cmp - histogram.json
```

The [source measurement code](https://github.com/edgaruribe369/fair-merge/blob/9506c99cb05350da55eaccd8a80725576a0a567e/exam/qwen4/newer_merge.py) defines the fourth entry of each text row as the number of disagreeing next-token argmax choices. The [original test plan](https://github.com/edgaruribe369/fair-merge/blob/9506c99cb05350da55eaccd8a80725576a0a567e/exam/qwen4/MARKS.md) describes the model, adapters and controls.

## How sensitive is the single-method decision?

The [sensitivity study](robustness.json) uses the original paired passage counts because separate histograms lose the pairing needed for deletions. For each fixed method and replacement budget, it maximizes extra failures against the best method in that family over adapters, thresholds and up to that many changed passage vectors. The new counts can lie anywhere from 0 to 240. This is a mathematical stress test. It does not assume any replacement vector can occur in a model.

| Family and best fixed method | Original 52 | Replace 1 | Replace 2 | Replace 5 | Drop 1, worst of all 51-passage samples |
| --- | ---: | ---: | ---: | ---: | ---: |
| U C L, method C | 7 | 9 | 11 | 15 | 8 |
| U C L F, method F | 1 | 2 | 3 | 8 | 1 |

At a threshold below 240, subtract a distinct rival's failure indicator from the fixed method's indicator. Each replacement may set this difference to one. Replace negative differences first, then zeros. The maximum gain is two per replacement. At 240 every method always passes. The script checks all one- and two-index deletions for each distinct frequency triple and recomputes every genuine leave-one-out reference. Its output contains aggregate costs only.

```sh
python3 -B robustness.py /path/to/results.json | cmp - robustness.json
```

Omit the file argument to use the same verified public download as the extractor.

## Credit and reuse

Please cite Edgar Uribe for this analysis and the original experiment. The original Python scripts here carry the [MIT license](LICENSE). Other materials have separate terms.

The fixture contains transformed data from Edgar Uribe, *Turn It Up, Then Round*, [fair-merge Qwen4 results](https://github.com/edgaruribe369/fair-merge/blob/9506c99cb05350da55eaccd8a80725576a0a567e/exam/qwen4/results.json), 2026, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) under the [upstream terms](https://github.com/edgaruribe369/fair-merge/blob/9506c99cb05350da55eaccd8a80725576a0a567e/README.md#license). The transformation counts frequencies of top-1 disagreements, drops the unmerged baseline and removes other per-passage statistics. The threshold sets, menus, optimal costs and verification records are new computations from that aggregate. The original file and upstream code are not bundled.
