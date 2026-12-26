# Minimal Intersection Obstructions to Coherence Recovery after Erasure

Edgar Uribe · Research preprint · 26 December 2026

[Paper](paper/Intersection-Obstructions.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Intersection-Obstructions.bib)

A receiver learns which subset of a distributed quantum encoding survives. The decoder must return the reference codeword exactly. We compare the recovered off-diagonal amplitude for a two-product reference against that for a product reference. One site is marked because the two product branches are orthogonal there.

**The exact criterion** uses an inclusion-minimal family of surviving subsets with empty total intersection. Such a family obstructs the product bound precisely when it contains at least two masks keeping the marked site and at least one mask losing it. In the absence of such an obstruction, one product encoding can simultaneously match or exceed the candidate's coherence on every mask. When an obstruction exists, some choice of reference and positive loss probabilities strictly improves on the product optimum.

## Work through an example

Run the site-pair test from this folder. The input uses zero-based site indices and lists surviving subsets.

```sh
python3 masks.py four-masks.json
```

In the example all triples of masks intersect, but the four masks have no site in common. With mark 1 the checker returns those four masks as a certificate. With mark 0 the same family passes. Mark 1 permits an ideal erasure code of amplitude 1 on the four masks, compared with the uniform product bound $\sqrt{3/4}$. The strict advantage persists when all nonmarked overlaps are positive and below one.

There is also a three-mask example with enlarged surviving subsets. Its exact decoder attains at least 0.819740906857, above the product bound of about 0.816496580928. A separate theorem characterizes perfect recovery with a fixed balanced cat reference using connected components of the co-erasure graph.

## Reproduce

Tested with Python 3.12, NumPy 2.3.5 and SymPy 1.14.0.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

| Script | Check |
|---|---|
| [masks.py](masks.py) | 2,100 site-pair searches compared with exhaustive enumeration of minimal empty intersections |
| [verify.py](verify.py) | 288 weighted projector checks and the symbolic three-mask decoder score |
| [examples.py](examples.py) | 56 exact-recovery constructions checked by direct partial traces, 540 coloring comparisons, and projector perturbation checks |

The experiments use synthetic tensor states. The symbolic example and the proofs determine the claimed comparisons. To rebuild the paper, run `sh paper/build.sh` with pdfLaTeX, BibTeX and the packages in [main.tex](paper/main.tex). Check the distributed hashes before building because TeX rewrites the PDF and records its creation time.

The [MIT license](LICENSE) applies to original software only. The manuscript, sample input, and test outputs are excluded.
