# How much does a compressed model change?

Edgar Uribe · 22 December 2026 · Working papers and software v0.1.0

An export can preserve more routing decisions, move the average prediction distribution less and still change too many next-token choices. In one trained model, a mixed-width export changed **171** decisions against **109** for ordinary six-bit rounding. The illustrative release limit was **163**.

[Model release paper](paper/Model-Release-Gates.pdf) · [Quantization paper](paper/Contrast-Rounding.pdf) · [Pilot instructions](gate-cli/) · [Portable Python ZIP](https://github.com/edgaruribe369/ntt-conformance-results/raw/refs/heads/main/trained-router/gate-cli/prediction-gate.zip)

**Product branch** · [Check individual examples as well as the global average](per-example/). On the Fair Merge snapshot all 13 ordinary bf16 merges met 99% global agreement. Of 1,248 individual text blocks, 153 fell below that level. Column-wise merging reduced this count to 59. The retrospective comparison uses existing per-text measurements.

## Start with a practical check

The [offline prediction gate](gate-cli/) compares two local prediction logs against a separately supplied roster. A model team can run it before shipping an adapter merge, a new quantization format or a runtime update. It uses the Python 3.12 standard library and outputs counts. Inputs stay local. No model weights are required by the comparison tool.

~~~sh
python3 -I gate-cli/prediction-gate.zip --demo
python3 -B -m unittest discover -s gate-cli -v
~~~

The demo uses generated rows. The [trained replay](gate-replay.json) separately covers 111 labeled comparisons of predictions generated from 15 trained models. Every gate decision matched the recorded loader decision. The check needs trusted inputs, an agreed tokenizer and fixed contexts. It measures agreement with a reference. Keep task accuracy, deployment cost and model identity as separate checks.

The ZIP has SHA-256 `f22eb566859ace5f70c5aa58403d6f8992637d9dcbc41711dfc9971324fc91d4`. Run `python3 -B gate-cli/build.py` to verify or rebuild it from source. Obtain this digest through a trusted revision.

## Two research questions

### 1. Which release should pass?

[When Fewer Routing Changes Fail a Model Release](paper/Model-Release-Gates.pdf) · [LaTeX](paper/release.tex) · [Pilot design](PLAN.md) · [Pilot results](results.json)

The 141 equal-byte row allocations were compared on calibration data per seed. The plan selected for lowest forward KL lost twice and tied once against uniform six on held-out KL. [Independent recomputation](independent/) matched all selected plans and release decisions. One auxiliary vote count changed with arithmetic precision.

We also asked what an evaluator could conclude if only the reference margins and total KL survived. For a 99% agreement promise and 16,384 positions, the summed divergence bound alone could clear **0 of 111** cases. Keeping positionwise divergence cleared **2**. Direct comparison cleared **59**. The bounds are conservative. An inconclusive bound gives no evidence of a failed model. The diagnostic was developed after the original runs.

The [Fair Merge reanalysis](fair-report/) uses existing large-model measurements on 13 of 18 planned pairs. Column-wise bf16 improved KL and top-1 disagreement each on 12 of 13, with different exceptions. Ordinary fp16 had lower KL on all 13. This comparison is sensitive to the permitted numeric formats.

### 2. Can an exporter better preserve a router without calibration?

[Quantizing Expert Score Differences on a Shared Grid](paper/Contrast-Rounding.pdf) · [LaTeX](paper/contrast.tex) · [Follow-up design](CONTRAST-PLAN.md) · [All seeds](contrast.json) · [Proof and checks](contrast-review/PROOF.md)

A common shift of all expert scores leaves ranking and normalized weights unchanged in exact arithmetic. The exporter exploits this by optimizing differences on a fixed grid. The nearest-point geometry is established. The experiment tests its finite packed implementation against several practical controls.

| Six-bit control | Median reduction in changed expert pairs | Median reduction in prediction KL | Both improved |
| --- | ---: | ---: | ---: |
| Ordinary per-row scaling | 31.7% | 30.6% | 11/12 |
| Midpoint centering | 1.1% | 12.8% | 5/12 |
| Same grid with nearest rounding | 17.0% | 19.9% | 7/12 |
| Column mean | 23.5% | 26.1% | 8/12 |
| Calibration-tuned mean | 5.1% | 20.5% | 6/12 |

The first row was primary. Each reduction is one minus the median of within-seed ratios. Both ordinary and optimized six-bit rounding predicted **77,926** characters correctly in aggregate. There is no measured increase in aggregate accuracy. The 12 runs share the same test text. All models are small single-router character predictors, trained on one CPU host. The tests do not establish large-transformer behavior, throughput gains or generalization to new tasks.

## Signed release experiment

The [loader](delivery/) checks a policy, two signatures and individually encrypted model components. The launcher in [ship.py](ship.py) tries four formats at two widths for each of twelve held-out seeds. In the [96 recorded cases](shipping.json), 47/48 six-bit and 1/48 four-bit candidates passed. Every accepted candidate was reloaded and rescored. The complete accepted six-bit package saved **15 bytes** versus ordinary rowwise rounding, compared with 20 bytes saved in the router itself. The pilot used an additional six width bytes in every format.

A signature binds a publisher to a claim. Verify that claim independently. The in-memory demo leaves metadata visible and supplies neither production key distribution nor durable rollback protection. It cannot hide decrypted weights from an authorized runtime. Do not deploy the research key handling as a service.

## Reproduce from a clean checkout

Use Python 3.12, [pinned packages](requirements.txt) and the [Tiny Shakespeare input](https://github.com/karpathy/char-rnn/blob/6f9487a6fe5b420b7ca9afb0d7c078e37c1d1b4e/data/tinyshakespeare/input.txt). Run from this project directory. The one corpus download below requires network access. The training and tests run offline. Choose a new output directory for each run. Raw inputs, prediction logs, private keys and model weights are excluded from the publication.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -m 700 local
INPUT="$PWD/local/input.txt"
curl --fail --location 'https://raw.githubusercontent.com/karpathy/char-rnn/6f9487a6fe5b420b7ca9afb0d7c078e37c1d1b4e/data/tinyshakespeare/input.txt' --output "$INPUT"
python3 -B train.py "$INPUT" local/models
python3 -B evaluate.py "$INPUT" local/models local/pilot.json
python3 -B contrast_train.py "$INPUT" local/fresh
python3 -B contrast.py "$INPUT" local/fresh local/contrast.json
python3 -B ship.py "$INPUT" local/fresh > local/shipping.json
python3 -B replay_gate.py "$INPUT" local/models local/fresh > local/replay.json
~~~

Input SHA-256 is `86c4e6aa9db7c042ec79f339dcb96d42b0075e16b8fc2e86bf0ca57e2dc565ed`. The trainer rejects mismatches. Different platforms and arithmetic libraries can produce different training trajectories. The strict replay and export checks compare with the archived measurements and can stop on those differences. Keep reruns separate from the archived cohort.

~~~sh
python3 -B -m unittest -v delivery.test_delivery
python3 -B -m delivery.delivery
python3 -B contrast-review/test_contrast.py -v
python3 -B contrast-review/test_export.py local/fresh --corpus "$INPUT"
python3 -B independent/recheck.py "$INPUT" local/models "$PWD" > local/recheck.json
~~~

The independent checks operate on the same host and frozen checkpoints. The [Fair Merge instructions](fair-report/) use their own pinned measurement archive. To rebuild either paper, run pdfLaTeX twice on its source with the listed LaTeX packages installed. Cite each work using [research.bib](../research.bib).

Original software and its usage documentation are [MIT licensed](LICENSE). The papers and original research measurements are separate works © 2026 Edgar Uribe. The [Fair Merge measurements and attribution](fair-report/) retain CC BY 4.0. The corpus is referenced at its upstream source.
