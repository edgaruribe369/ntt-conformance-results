# Exact Erasure Coherence for Unequal Cat References

Edgar Uribe · Research preprint · 26 December 2026

[Read the PDF](paper/Unequal-Cat.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Unequal-Cat.bib)

The reference is a superposition of the all-zero and all-one qubit strings. Its two branch probabilities are prescribed. The decoder knows which sites were erased and must return the logical zero exactly when given the reference.

## Results

- **Perfect recovery under arbitrary erasure patterns.** Join sites whenever an erased subset contains them together. The counts of components that are erased whole, erased only partially, or never erased determine exactly which branch weights permit perfect recovery. The paper gives realizing signals, including the two cases that need signs to cancel cross terms.
- **Exact optimum below perfect recovery.** For uniform loss of one of at least four sites, the paper gives a three-piece formula for the best coherence amplitude at every branch weight. It also applies to uniform loss of one whole block from a partition into at least four repetition blocks. The sparse explicit witness uses a signed graph on the sites.
- **Several sites erased uniformly.** When at least two sites are erased and at least three survive, the optimum equals the product-reference value for every branch weight.

For four sites under uniform loss of one site, the product-reference amplitude is about 0.8660254. Branch probability 0.10 gives the exact optimum $\sqrt{33/40}\approx 0.9082951$. At probability 0.25 the optimum is about 0.9659258. At balance the code recovers the entire qubit. The $p=2/n$ Dicke-code endpoint was already given by Bravyi, Lee, Li and Yoshida. The paper identifies that endpoint and proves the intervening optimal values.

## Reproduce

Run from this folder with Python 3.12 and NumPy 2.3.5.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

[verify_weights.py](verify_weights.py) checks 3,446 perfect signals, 188 single-deletion scores, 5,277 multi-deletion scores, and 210 direct partial traces. [validate.py](validate.py) independently checks concrete masks, sparse and dense phase assignments, and repetition-block cases. The inputs are synthetic states and exact formulas. No device measurements were used.

Run `sh paper/build.sh` with pdfLaTeX, BibTeX, and Matplotlib to regenerate the paper and its plot. Matplotlib 3.10.8 was used for the distributed plot. Verify the hashes before rebuilding because TeX writes creation times in the PDF.

The [MIT license](LICENSE) applies to the original software only. The manuscript, plot, and test outputs are excluded.
