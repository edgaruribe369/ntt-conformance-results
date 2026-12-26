# The Last Privacy Reversal in Repeated Qubit Measurements

**Edgar Uribe** · December 26, 2026 · Research preprint

[Read the paper](paper/Last-Reversal.pdf) · [Main proofs](paper/main.tex) · [Uniform tail proof](paper/tail.tex) · [Bibliography](paper/references.bib) · [Citation](Last-Reversal.bib)

## When do the rankings stop changing?

Two measurement devices report a fair label and a sign. One device concentrates all input dependence in one label. The other spreads it evenly across both. These are also two ways a pair of sites can be lost in an ideal seven-qubit memory.

We ask how closely a source independent of the input could imitate the lost outputs, allowing an external reference, entangled inputs and correlated replacement outputs. Lower half diamond distance means a closer imitation. Both distances are nondecreasing in the number of independent blocks, even though their order can change.

The [first study](../spin-privacy/) established the last switch at one particular strength. The [arithmetic study](../quantum-parity/) counted early reversals in a growing window. This preprint addresses the **last switch and total count over all lengths** as amplitude x tends to zero. The two radius pairs are (2x, 0) and (√2 x, √2 x). Write p = x².

| Quantity | Leading estimate as p approaches zero |
| --- | ---: |
| Last block count n with opposite strict rankings at n and n+1 | 2.19373 / p |
| Number of such adjacent changes over all n | 1.047 / p |

Theorem 1 gives the exact constants by an equation and a phase-area integral. The displayed coefficients are numerical approximations. The theorem gives no rounding rule for the last change at a specific finite strength.

The proof averages a randomized binomial test over the active count before optimizing its common selection probability. Fluctuations smooth one of the two arithmetic phases. The second still depends on parity. A separate tail estimate rules out later returns beyond this scale.

## A finite example

At x = 1/1000, integer intervals give the following signs. P is the concentrated device and Q the equal-radius device.

| Blocks | n times the distance difference P minus Q | Closer to constant |
| ---: | ---: | --- |
| 999,999 | +0.06035594 | Q |
| 1,000,000 | −0.11259497 | P |
| 1,000,001 | +0.05980129 | Q |

[Outward-rounded bounds](million.csv) certify the signs independently of the asymptotic approximation. At the middle length both distances are near 0.5205. The absolute gap is about 0.000000113. It is a small mathematical difference, and the paper explains the experimental precision it could require. All inputs are constructed ideal channels. There are no hardware measurements, external datasets or protocol security claims.

## Reproduce

Run from this folder with Python 3.10 or later. The rigorous three-length certificate requires only the standard library.

```sh
python3 million.py | cmp - million.csv
```

For the full suite, run `sh test.sh` with NumPy and SciPy installed, a POSIX shell and cmp. The reference environment used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Keep assertions enabled. No network, package installation or remote execution is used.

- [million.py](million.py) bounds omitted tails and carries probability intervals as integers with denominator 2²⁵⁶.
- [central.py](central.py) uses a separate floating-point binomial recurrence and slope optimization. Its command-line examples use x = c/√n, so x varies down a fixed-c series.
- [rates.py](rates.py) computes the critical parameter, phase areas and count integral by quadrature.
- [check.py](check.py) compares two numerical approaches to the area and checks the finite probabilities against the interval file.
- [figure.py](figure.py) regenerates [area.tex](paper/area.tex). The figure and count estimates use numerical quadrature without certified quadrature error bounds.

Verify the original distribution with `sha256sum -c SHA256SUMS` before rebuilding. Run `sh paper/build.sh` with pdfLaTeX, BibTeX and the packages listed in [main.tex](paper/main.tex). PDF metadata can vary across builds.

## Citation and terms

Cite Edgar Uribe, *The Last Privacy Reversal in Repeated Qubit Measurements* (2026), research preprint. [Citation metadata](CITATION.cff) and [BibTeX](Last-Reversal.bib) are supplied. The [MIT license](LICENSE) covers original software only. The manuscript, data and third-party works are excluded.
