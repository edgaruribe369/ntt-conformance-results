# Frozen-router cross-check

Edgar Uribe · 22 December 2026 · MIT

**The route-selection result survives an independent calculation.** For seed 307 the plan selected for fewer calibration route changes altered 143 test expert sets, versus 161 for uniform six-bit precision. It nevertheless changed 171 next-character predictions, versus 109. At 99% agreement, 16,384 trials permit at most 163 disagreements. The route plan exceeds this by eight. The uniform plan clears it by 54. Agreement here is with the original model. It differs from correctness against the text.

## Recompute

Use the trusted study source directory, the original Tiny Shakespeare bytes and the frozen NumPy checkpoints. The computation runs offline. Pass the directory containing `train.py` and `results.json` as the third argument.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B recheck.py "$INPUT" "$MODELS" "$STUDY" > replay.json
~~~

The recorded [recheck.json](recheck.json) used NumPy 2.3.5. Small floating-point differences across platforms are possible. The three files in the models directory used for this run had these SHA-256 digests.

| Checkpoint | SHA-256 |
| --- | --- |
| 101.npz | `504628f15094e216ef5ed2bd77a5263e975a5f43410792d611657b875a5bcb62` |
| 211.npz | `ea1c433fac5abd0cc26427b69bf0c203e74a3d5b1360d14c672a2d918593f698` |
| 307.npz | `2c7a6d1a07933c3ec943578a8478494477005152207b2acb9015317816732a15` |

[recheck.py](recheck.py) reconstructs the sorted byte alphabet, slices 16-character contexts and evaluates the fixed network with double-precision tensor contractions. It directly rounds and reconstructs rows with FP32 scales, finds the two winners by successive maxima, blends logits using a relative exponential and normalizes with a log-add-exp reduction. It never imports the study evaluator. The only use of the submitted training module is to obtain its analytic gradient for comparison.

## Results and precision limits

- All 141 allowed width vectors were recalculated on 4,096 calibration contexts for each seed. All six selected plans matched. Selecting by calibration KL produced two worse held-out KL values and one tie with uniform six-bit precision. The primary all-seeds improvement hypothesis failed.
- Across all 18 held-out configurations, route changes, changed predictions, changed predictions retaining the original expert set, and text-correct counts matched exactly. Mean forward KL agreed within 2.66 × 10⁻¹⁰ nats and mean negative log likelihood within 6.16 × 10⁻⁹ nats. Recomputing the pass counts reproduced all 15 threshold decisions.
- One auxiliary count depended on arithmetic precision. In seed 211 at uniform four bits, the smaller-ID expert's absolute vote shift at zero-based target byte 1,066,185 was 0.009999871254 in FP32 and 0.010000089631 in double precision. The strict one-percentage-point test counts 8,741 native cases and 8,742 double-precision cases. Keep the native count when describing the original run. The discrepancy changes no release decision.

## Comparing the same contexts

This post-hoc comparison restricts each seed to contexts where both plans preserve the reference model’s unordered expert pair. The four middle columns classify disagreements with the reference next-character prediction. They sum to the common population.

| Seed | Common contexts | Both disagree | Route plan only | Uniform six only | Neither | Vote shifts >1 pp, route / uniform |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 101 | 16,259 | 58 | 0 | 0 | 16,201 | 1,042 / 1,042 |
| 211 | 16,146 | 30 | 42 | 30 | 16,044 | 1,724 / 2,023 |
| 307 | 16,188 | 66 | 83 | 20 | 16,019 | 4,468 / 2,199 |

On the shared seed-307 subset, the route plan has 149 disagreements and uniform six has 86. The net excess of 63 on those contexts accounts for the overall gap of 62, with a difference of minus one elsewhere. The model inputs and expert logits are fixed. Changes to the two mixing weights alone can change the winning character. This subset is selected by the observed models, and neighboring contexts overlap. These counts give no independent-sample guarantee.

## Derivative check and scope

For seed 307, the first 32 training contexts were used to compare the submitted gradient with central differences of the independently evaluated mean loss. Each of the five tensors received one coordinate perturbation at its largest absolute gradient and four deterministic random unit directions. With step 10⁻⁵ all 25 comparisons preserved both winning expert IDs in order. The largest absolute directional-derivative error was below 5.38 × 10⁻¹¹.

This checks local derivatives inside a fixed routing region. It does not test derivatives at ties. This is an independent implementation on the same machine, using the same frozen weights. Training was not repeated. The check neither exercises the serialized bitstream nor opens a signed release. It tests the numerical decisions those separate operations are intended to carry.
