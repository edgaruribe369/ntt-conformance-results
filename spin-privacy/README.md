# Privacy Rankings Reverse under Repeated Qubit Loss

**Edgar Uribe** · December 26, 2026 · Research preprint

[Read the paper](paper/Spin-Privacy.pdf) · [Exact results](exact.csv) · [BibTeX](Spin-Privacy.bib) · [Source](paper/main.tex) · [Graph proof](paper/geometry.tex)

If two sites in a quantum memory disappear, the five survivors and the two lost sites answer different questions. Can the survivors reconstruct the logical qubit? How close is the lost pair to a system whose output is independent of the logical input?

For one seven-qubit encoding, compare losing sites 1 and 2 (parallel transitions) with losing sites 1 and 5 (perpendicular transitions). The latter always gives a smaller optimal recovery error. The better choice for privacy **changes seven times** at strength p = 1/9.

| Independently encoded blocks | Smaller privacy error |
| --- | --- |
| 1–7 | Parallel |
| 8 | Perpendicular |
| 9–10 | Parallel |
| 11 | Perpendicular |
| 12 | Parallel |
| 13–14 | Perpendicular |
| 15 | Parallel |
| 16 and every larger block count | Perpendicular |

The privacy error is half diamond distance to the nearest input-independent channel, allowing correlated replacement outputs. Both privacy errors tend to one. The result depends on what the replacement can do. At three blocks, requiring the replacement to produce independent fair parity labels already changes the ranking. Section 7 gives a diagnostic for a lab and a stability interval for the switches at 8 and 9.

## What the proof covers

- Theorems 1–2 reduce optimal recovery and privacy to calculations with two measurement radii. The list formula also covers other labelled binary qubit measurements.
- Theorem 4 gives a two-versus-five construction outside the Hamming support of [When Two Qubits Disappear](../pair-loss/). Appendix A proves the bipartite criterion through strength 1/10 for aligned, balanced, two-uniform spin-flip seeds at positive strength.
- Section 5 relates the exponent to [Berta and Yao, Eq. (35)](https://arxiv.org/abs/2505.06050) and proves how phase geometry orders the rates.
- Theorem 7 joins exact finite calculations to a rationally certified analytic bound. The final switch at 16 is specific to this example.

These results concern a fixed known pair lost in each ideal, independent block. Inputs can be entangled across blocks and with a reference. A joint decoder is allowed. The simulations use constructed states, with no hardware samples, remote services, or third-party data. The paper gives no device security guarantee. If exact two-erasure correction is the only goal, a distance-three code already suffices.

## Reproduce locally

From this directory, run `sh test.sh`. The full run uses a POSIX shell, cmp, Python 3.10 or newer, NumPy and SciPy. The recorded run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Keep assertions enabled. No packages are installed by the scripts.

For just the exact ordering proof, the Python standard library suffices.

```sh
python3 certificate.py > regenerated.csv
cmp regenerated.csv exact.csv
python3 interval.py
python3 tail.py
```

- `certificate.py` writes 32 exact rows. Divide `parallel_num` and `fixed_num` by `den`. For perpendicular use (perp_a + perp_b × √2) / den. Decimals truncate at nine places. The parallel optimizer checks equality with a dual bound.
- `interval.py` compares a list witness with exact quadratic surds over 146 intervals covering 16 through 2,100. Use `python3 interval.py --individual` to check each length separately. `tail.py` checks rational bounds needed for every length from 2,100 onward.
- `validate.py` tests all list sizes through 10, the stated perturbation margins and small noncommuting measurement matrices with reference inputs.
- `graph.py` and `memory.py` build 234 seeds and test 1,638 single and 4,914 double erasures. The maximum Gram or Bell residual in the recorded run was 1.55 × 10⁻¹⁵.
- `check.py` independently solves 36 linear programs and 18 fixed comparisons. It also checks numerical exponents against fixed-product optimizations. Floating-point results can vary slightly with numerical libraries.

Build the PDF with `sh paper/build.sh` using pdfLaTeX and BibTeX with the packages named in [main.tex](paper/main.tex). The bibliography and generated BBL are included. Use `sha256sum -c SHA256SUMS` before rebuilding to verify the distributed bytes. Rebuilding may change PDF metadata.

## Attribution and terms

Cite Edgar Uribe, *Privacy Rankings Reverse under Repeated Qubit Loss* (2026), research preprint. [Citation metadata](CITATION.cff) and [BibTeX](Spin-Privacy.bib) accompany the paper. The [MIT license](LICENSE) applies only to original software. The manuscript, data and third-party works are outside this grant.
