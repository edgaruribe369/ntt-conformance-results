# Post-quantum cryptography and model deployment

[Edgar Uribe](https://github.com/edgaruribe369) · [All citations](research.bib) · [Study archive](studies/)

**New working papers** · [When Fewer Routing Changes Fail a Model Release](trained-router/paper/Model-Release-Gates.pdf) · [Quantizing Expert Score Differences on a Shared Grid](trained-router/paper/Contrast-Rounding.pdf)

On one trained model a compressed router changed fewer expert choices and had lower average prediction divergence, yet failed a 99% next-character agreement requirement. [Try the offline prediction gate](trained-router/gate-cli/) or [reproduce both studies](trained-router/).

**[Product pilot for per-example checks](https://github.com/edgaruribe369/ntt-conformance-results/tree/7e8601a3387f2e9d306847205daad5280dcb183e/trained-router/per-example)** · In published Fair Merge measurements, all 13 ordinary bf16 merges met 99% agreement overall. Of 1,248 text blocks, 153 fell below that threshold with ordinary bf16, 59 with column-wise bf16 and one with ordinary fp16. These counts describe fidelity on fixed inputs.

**Earlier work** · [How Many Bits Preserve the Experts?](private-router/paper/Private-Routers.pdf) · [Expert vote stability](private-router/quality/) · [Signed model components](private-router/bundle/)

## Projects

| Research area | Start here | Paper or results | Reproduce |
| --- | --- | --- | --- |
| Model release quality | [Prediction gate](trained-router/gate-cli/) | [Release paper](trained-router/paper/Model-Release-Gates.pdf) | [111 comparisons](trained-router/gate-replay.json) · [Adapter analysis](trained-router/fair-report/) |
| Trained expert routers | [Rounding experiment](trained-router/) | [Quantization paper](trained-router/paper/Contrast-Rounding.pdf) | [Follow-up results](trained-router/contrast.json) · [Checks](trained-router/contrast-review/) |
| LLMs and cryptography | [Encrypted expert routers](private-router/) | [Working paper](private-router/paper/Private-Routers.pdf) | [Loader](private-router/deployment.py) · [All tests](private-router/reproduce.py) |
| TLS migration | [PQ migration audit](pq-migration-audit/) | [TLS white paper](studies/2026-12-22/TLS-Connection-Evidence.pdf) | [Examples](pq-migration-audit/examples/) · [AWS importer](pq-migration-audit/alb/) |
| Digital signatures | [ML-DSA verification scheduling](mldsa-verification/) | [Paired timings](mldsa-verification/summary.csv) | [OpenSSL benchmark](mldsa-verification/bench.c) · [Math checks](mldsa-verification/check_schedule.py) |
| Software testing | [Release report quality](test-report-quality/) | [White paper](studies/2026-12-22/Test-Report-Evidence.pdf) | [Test cases](studies/2026-12-22/retry-study/) |
| ML-KEM and ML-DSA | [NTT transform conformance](ntt-transforms/) | [Original timing study](ntt-transforms/#where-the-time-went) | [Comparison design](ntt-transforms/#why-the-baseline-matters) |

These are independent working papers and local experiments. The original router study used synthetic weights. The follow-ups use small trained character models and separately analyze published adapter results. The TLS study uses controlled connections. The timing studies describe one machine. Each project states its own limits and licensing terms.

## Related work on model weights

- [Weight Lab](https://github.com/edgaruribe369/weight-lab) collects papers about quantization, expert routing and low-rank updates.
- [Rounded Away](https://github.com/edgaruribe369/rounded-away) studies how much information survives rounding.
- [Fair Merge](https://github.com/edgaruribe369/fair-merge) studies precision loss when merging adapters.
- [Birthday Test](https://github.com/edgaruribe369/birthday-test) studies the history of quantized weights.

## Original transform study

The [NTT project](ntt-transforms/) retains the original measurements and citation. Earlier white papers and fixtures remain at their [dated paths](studies/2026-12-22/). Use [research.bib](research.bib) to cite an individual paper or experiment.
