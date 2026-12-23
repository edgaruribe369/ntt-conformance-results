# Literature review for papers 5 and 6

Edgar Uribe · 23 December 2026 · Working papers pending author and independent review

## Scope and method

The [source directory](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes) contained an introductory directory and 222 numbered entries. We checked the directory names and tree identifiers against the previous inventory. The [screening record](screening-3.csv) is a title-level screen of those 222 entries, followed by closer reading of candidate material. It is not a full review of every proof. We excluded transport protocols, graph theory and the four previous mathematics topics. The two studies develop application questions using examples from the original introductions. They do not depend on the validity of the headline claims.

Each review used two passes. The first followed terminology from the source and the application area. The second looked for the mathematical claim under other names, including an independent search by another AI assistant. We also checked narrow matches after formulating the claims. Searches covered indexed research articles, preprints, author copies, bibliographies and application documents. Links below identify the closest material found. This is a bounded search without a claim of exhaustive coverage or priority. The computations and proofs should be assessed on their own merits.

## 5. Ambiguity in Cyclic Records with a Minimum Transition Spacing

**Source.** The [overview of Note 181](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000181-shift-conjugacy-decidable/README.md), [introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000181-shift-conjugacy-decidable/tex/intro.tex) and [related work](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000181-shift-conjugacy-decidable/tex/related.tex) describe finite forbidden lists, local recoding and a decision problem for infinite systems. We retain the ban on consecutive ones and study one specified comparison on indexed circular words. We do not claim that this comparison is reversible or that it decides conjugacy.

### Pass one · symbolic dynamics and physical recording

Searches included “golden mean shift almost invertible factor”, “circular binary strings Lucas words”, “differential precoding RLL” and “17PP minimum spacing”.

| Established work | Overlap and implication |
|---|---|
| [Meester and Steif, 2001](https://msp.org/pjm/2001/200-2/pjm-v200-n2-p08-p.pdf) | The one-dimensional example uses the lag-one rule up to output complementation. Its almost invertibility is prior work. |
| [Liu, Wong, Lam and Im, CPM 2025](https://doi.org/10.4230/LIPIcs.CPM.2025.22) | Circular forbidden-run words and their generation are established. We use elementary Fibonacci counting, with no claim of a new enumeration algorithm for Lucas words. |
| [Marcus, Roth and Siegel, chapter 1](https://personal.math.ubc.ca/~marcus/Handbook/chapter1.pdf) and [Blu-ray Disc Association, section 9](https://blog.ligos.net/images/The-Reliability-Of-Optical-Disks/BD-ROM_physical_format_specifications-18327.pdf#page=23) | Minimum spacings and recording constraints have physical applications. 17PP also has other restrictions. The delayed circular log is a proposed model and the numerical results are not performance figures for optical media. |

### Pass two · simultaneous returns and the missing-state problem

Searches included “finite cyclic preimage counts delayed difference”, “golden mean periodic preimages”, “Poisson runs rare patterns Markov” and “nonconventional Poisson returns shrinking cylinders”. The second pass sought a direct result for multiple visits, multiplicity or the reconstruction limit.

- [Godbole, 1991](https://doi.org/10.2307/1427680) studies runs and word patterns, including a two-state Markov setting. A rare-event approximation alone cannot price the size of a reconstruction class.
- [Kifer and Rapaport, section 2](https://arxiv.org/abs/1211.5238) study simultaneous returns and compound Poisson limits. Here the number of required comparisons per residue grows, the sampling law is circular, and a competing interval can contain multiple residues.
- The sparse-event argument uses established methods of factorial moments and entropy. The working contribution is the explicit interval count, the singleton generating function, a joint ambiguity and best-success limit, the sharp reference budget and finite checks for this family. We did not locate this combined calculation in the material reviewed. The weighted and label experiments test its practical boundaries.

**What could change the assessment.** An earlier periodic preimage formula for delayed differences with this forbidden word could subsume the recurrence or the limit. The paper gives a direct derivation. The data compare assumptions rather than asserting a change to an existing recording standard.

## 6. Optimal Random Tests for a Paired Hyperplane Cover

**Source.** The [overview of Note 218](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/README.md) and its [upper-bound construction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/tex/intro.tex) credit the paired cover to [Linial and Radhakrishnan, 2005](https://doi.org/10.1016/j.jcta.2004.07.012). Complementing the second bit in each pair is just a change of variables. The minimum-size question and competing priority claims mentioned in the note are outside our result.

### Pass one · covers and weighted testing

Searches included “essential covers private vertices”, “biased random test patterns fault coverage”, “programmable weights TESTCHIP” and “weighted test length single faults”.

- The paired equations, private vertices and direct deterministic list are inherited from the original construction.
- [Wunderlich, 1990](https://www.iti.uni-stuttgart.de/fileadmin/rami/files/publications/1990/TCAD_Wunde1990.pdf) already optimizes biased random patterns, including multiple distributions. Our stationary restriction is narrower.
- [Ströle and Wunderlich, 1991](https://www.iti.uni-stuttgart.de/fileadmin/rami/files/publications/1991/IJSSC_StroeW1991.pdf) describe a seven-weight menu, programmable pattern generation and the implications of quantization. The paper borrows the menu. The independence assumptions, circuit and throughput example are modeled separately.

### Pass two · stochastic comparisons and fixed counts

Searches included “coupon collector null coupon optimality”, “geometric mean rate maximum exponentials”, “independent Bernoulli exactly one discovery”, “coupon collector fixed product stochastic ordering” and “fixed length coverage private witnesses”. We looked specifically for results that allow the idle probability to change during balancing.

| Established work | Effect on the claim |
|---|---|
| [Anceaume, Busnel, Schulte-Geers and Sericola, 2015](https://arxiv.org/abs/1504.03878) | The inclusion-exclusion law and stochastic comparison at fixed null mass are known. In this application the product of agreement rates is fixed, and the null mass changes. |
| [Khaledi and Kochar, Theorem 2.1](https://web.pdx.edu/~kochar/Papers/d_papers/jap2000.pdf) | The geometric-mean comparison of exponential maxima already implies a route to equalization under Poisson sampling. We give credit for that route and use a coefficient argument for fixed sample counts. |
| [Erdős and Rényi, 1961](https://static.renyi.hu/renyi_cikkek/1961_on_a_classical_problem_of_probability_theory.pdf) | The coupon-collection limit is classical. The calculation rescales it for an isolated mismatch and accounts for the extra aggregate coupon. |

The working contribution is the fixed-count comparison at fixed aggregate mass, the optimizer bracket, the discrete menu corollary and 75 reproducible integer decisions. We did not find the same combined result. A more general stochastic ordering of unequal coupon laws could imply part of the comparison. The results apply only to the declared generator and fault model. They do not imply a field defect probability or a general lower bound for phased or deterministic testing.

## Reproduction and review status

Run `python3 -B verify-third.py` from the [collection](README.md) to check the source inventory, exact counts, tests, figures and numerical files. Tables are derived from the models, without device traces. ChatGPT assisted in both searches, derivations, implementation and manuscript drafting. Internal consistency checks do not constitute independent scholarly peer review or an arXiv submission.
