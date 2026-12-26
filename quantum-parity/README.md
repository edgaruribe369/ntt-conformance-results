# An Arithmetic Law for Privacy Reversals in Repeated Qubit Measurements

**Edgar Uribe** · December 26, 2026 · Research preprint

[Paper](paper/Parity-Windows.pdf) · [Proofs and LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](Parity-Windows.bib) · [Test suite](test.sh)

## The result

Compare two ways to lose a pair of sites in a seven-qubit quantum memory. How accurately could an input-independent source imitate what was lost? The answer depends on the number of independently encoded blocks, even when the same two sites are lost every time. We allow an entangled reference and a replacement state with arbitrary correlations across blocks.

The [earlier study](../spin-privacy/) found seven changes of rank at strength p = 1/9. Here the amplitude x = √p varies between experiments. At a fixed amplitude of 1/1000, the order changes **176 times in succession**. There is no uniform upper bound on the number of reversals across amplitudes. The optimal recovery ranking stays fixed.

For the first N blocks, choosing 0 < x ≤ 1/(8N) guarantees alternation throughout. The first exception occurs asymptotically near 1/(4√2 x). Later, the two leading oscillations have periods 2 and 2√2 in the variable t = nx. Pell approximations predict intervals where they align again.

**The frequency has a specific limit.** Choose a fixed exponent β strictly between 1 and 4/3. Count adjacent changes of rank through floor(x^(-β)) and divide by the number of adjacent comparisons. As x approaches zero the fraction tends to 1/√2 − (3√2/8) ln 3, about 12.448%. This percentage is neither a hardware error rate nor a fixed-strength long-run frequency.

## Worked example

At x = 1/50 the first alternating run ends at block 10. At blocks 699, 700 and 701 the signs of the distance difference are −, +, −. At 1199, 1200 and 1201 they are +, −, +. Positive means the perpendicular layout is closer to constant. The gap at 700 is only about 0.00000506. Section 6 explains why the experimental accuracy required may be demanding.

- [Early lengths](early.csv) lists the first exception for eight integer values of m = 1/x.
- [Late comparisons](late.csv) includes 14 exact rankings with distances and optimizing list fractions truncated to 12 decimals.
- [Figure 1 source](profile.py) constructs the two limiting profiles by joining their exact linear pieces, with coordinates rounded for printing.

## Reproduction

From this folder run `sh test.sh`. The full check requires Python 3.10 or newer, NumPy, SciPy, a POSIX shell and cmp. Tested with NumPy 2.3.5 and SciPy 1.17.0. All programs run locally. Inputs are mathematical constructions, with no device measurements or external datasets.

The exact comparisons and figure require only standard Python. Leave assertions enabled.

```sh
python3 list_check.py
python3 list_check.py --late
python3 profile.py
```

The optimizer in [list_check.py](list_check.py) works with integers and quadratic surds. It checks all ranks by direct enumeration through eight blocks for three strengths. The early search verifies its median-list hypothesis at each step and raises an error if that shortcut ceases to apply. For a general single comparison call `list_check.late(n,m)` with n ≥ 1 and integer m ≥ 3.

[Audit](audit.py) uses an independent floating-point optimizer, binomial quantiles and midpoint integration. In the recorded run the largest discrepancy from the late table was below 9 × 10⁻¹². [Memory check](memory.py) rebuilds the encoding and all 21 pair channels at 85 parameter settings. The largest effect matrix residual was below 2 × 10⁻¹⁵.

Use `sha256sum -c SHA256SUMS` before rebuilding to check the published files. Run `sh paper/build.sh` with pdfLaTeX and BibTeX to regenerate the PDF. The generated figure source and BBL are supplied. PDF metadata may vary.

## Citation and license

Cite Edgar Uribe, *An Arithmetic Law for Privacy Reversals in Repeated Qubit Measurements* (2026), research preprint. [Citation metadata](CITATION.cff) and [BibTeX](Parity-Windows.bib) are included. The [MIT license](LICENSE) covers original code only. It excludes the manuscript, data and third-party works.
