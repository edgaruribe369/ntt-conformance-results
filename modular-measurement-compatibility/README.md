# Exact Compatibility of Noisy Modular Position and Fourier Measurements

**Edgar Uribe · 30 December 2026**

[Preprint](paper/Modular-Measurement-Compatibility.pdf) · [BibTeX](Modular-Measurement-Compatibility.bib) · [RIS](Modular-Measurement-Compatibility.ris)

For cyclic dimension \(d\) and local outcome moduli \(a,b\mid d\), the joint-measurability region under globally uniform output noise is set by \(\gcd(d,ab)\). If \(ab\mid d\), the sharp measurements commute. Otherwise visibilities \(\eta_A,\eta_B\) are compatible exactly when

\[
\eta_A+\eta_B\le1+2\sqrt{\frac{(1-\eta_A)(1-\eta_B)}{\gcd(d,ab)}}.
\]

The proof gives explicit sector parents and extends to coset measurements over finite abelian groups. It also bounds the effect of biased classical replacement and gives a linear witness from active and incorrect outcome rates. The eight-label example in dimension sixteen has exact threshold \(3/5\); its joint measurement is tested using exact rational arithmetic for both cyclic and four-qubit Fourier factors. Finite-sample values are calculated for the stated model.

## Reproduce

From this directory:

    ./test.sh
    sha256sum -c SHA256SUMS
    ./paper/build.sh

The tests use standard-library Python 3.10 or later. They use generated finite groups, rational parent effects and bounded numerical grids for threshold comparisons. The PDF build uses pdfLaTeX and BibTeX with a fixed default build timestamp.

The MIT license applies to original code in this folder. The manuscript and cited works retain their respective terms.
