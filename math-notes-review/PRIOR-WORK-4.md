# Literature checks for papers 7 and 8

Edgar Uribe · 23 December 2026 · Working papers with AI assistance

## Selection and limits

The [screening register](screening-4.csv) covers the 222 numbered directories in [the original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes). It preserves directory names, tree IDs and links. The first pass over the collection used directory titles. The selected notes received a closer reading of their summaries and relevant source sections. This was not a line-by-line review of 222 papers or an independent verification of Anthropic's proofs.

We set aside the six earlier mathematics topics, TLS and graph theory. Among the remaining candidates, the two below offered a mathematical question with a concrete decision, a checkable finite calculation and data from an application. The application questions are ours. They do not come from the original notes.

Each literature check began with the closest named problem. A second search used different terminology, including an independent review of nearby results. The entries below record overlaps, limits on access and the proposed distinction. Search results are incomplete evidence for priority. No claim of a first result or of superseding either Anthropic note is made.

## 7. The Exact Cost of Reading a Finite Majority

**Starting point.** [Note 151](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas/README.md) and its [introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas/tex/intro.tex) consider formulas for the majority function. The [new paper](07-sequential-majority/main.pdf) asks how many distinct votes a randomized reader needs in expectation with an absolute margin promise and a uniform decision-error limit. A formula-size bound and an expected stopping time measure different resources.

### First check — sequential tests and finite sampling

Search terms included *sequential tests hypergeometric finite populations*, *optimal sequential multiple hypothesis tests constrained expected cost*, and *without replacement confidence sequences*.

- [Lai (1979)](https://doi.org/10.1214/aos/1176344554) is a direct historical reference for this experiment. Only bibliographic information was available in this review. The precise scope of its optimality statements remains an open comparison. [Xiong's dissertation abstract](https://docs.lib.purdue.edu/dissertations/AAI9334445/) describes truncated generalized likelihood-ratio tests, power and expected sample sizes.
- [Novikov (2009), Remark 6](https://dml.cz/bitstream/handle/10338.dmlcz/140077/Kybernetika_45-2009-2_8.pdf) provides the general backward recursion and randomization at indifference. The use of a Lagrange multiplier to price observations is established.
- [Waudby-Smith and Ramdas (2020)](https://arxiv.org/abs/2006.04347) give time-uniform inference under sampling without replacement. [Kato and Nakagawa (2026), Theorem 3.1 and Appendix C](https://arxiv.org/abs/2604.06116) use coupled permutations to control endpoint error. Their error-spending construction and exact finite evaluation are close precedents. Their objective leaves the minimization of expected sample size separate.

### Second check — least favorable tallies, stopping times and ensemble decisions

The search shifted to *least favorable finite population expected duration*, *folded hypergeometric bridge stopping*, *randomized query complexity gap majority expected depth*, and *urn model ensemble early stopping*. In particular, the second pass looked for a result that orders duration as well as errors.

- [Vora (2019)](https://arxiv.org/abs/1902.00999) uses two-point priors and closest losing tallies in an election audit with a possible full count. That application has an asymmetric risk criterion.
- [Göös and Maystre (2021), §§1.4 and 2](https://doi.org/10.4230/LIPIcs.CCC.2021.18) discuss gap majority and the distinction between mean and maximum query depth. Their asymptotic composition results give useful context for a finite frontier.
- [Hernández-Lobato, Martínez-Muñoz and Suárez (2009)](https://doi.org/10.1109/TPAMI.2008.204) and [Soto, Suárez and Martínez-Muñoz (2016), §2](https://papers.nips.cc/paper_files/paper/2016/file/d1a21da7bca4abff8b0b61b87597de73-Paper.pdf) already study early decisions in ensembles. The latter samples without replacement and uses posterior confidence. Early exit itself is established.

**What remains to compare.** The proposed result combines a symmetric stopping region, stochastic ordering of the absolute lead conditioned on the final tally, a least-favorable pair for both risk and expected duration, and exact mixing of supporting policies. We found no single inspected source for the entire combination. Checking Lai's full text and any related finite minimax work is a priority before submitting. [The Wine experiment](07-sequential-majority/WINE.md) shows the consequences of an incorrect promise. It is neither a forecast of production latency nor an improved classifier claim.

## 8. Robust Angle Design for Cascaded Polarizers

**Starting point.** [Note 191](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable/README.md) uses the [image and kernel of a rank-one map](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable/tex/idea.tex) to explain when a matrix product vanishes. See also [Bournez and Branicky (2002)](https://www.lix.polytechnique.fr/~bournez/load/Papier-TOCS-2002.pdf). The [new paper](08-polarizer-stacks/main.pdf) studies the size of a prescribed finite product of real projections. It makes no inference about undecidability in optical instruments.

### First check — nominal design and convex bounds

Search terms included *Malus law optimal number of intermediate polarizers absorption*, *equal angles log cosine*, *convex expectation bounded support mean* and *countermonotonic bivariate coupling*.

- [Sahu, Nain and Singh (2020), §III](https://doi.org/10.1119/10.0000297) derive nominal transmission, equal steps, optimal count and the leading small-loss law. Their normalization includes the final analyzer's aligned loss. That factor does not change the optimizing count at fixed transmission. [Lessard (2022)](https://laurentlessard.com/bookproofs/polarization-puzzle/) uses a field-amplitude formulation.
- [Edmundson (1957)](https://www.rand.org/pubs/papers/P982.html) and [Madansky (1959)](https://doi.org/10.1214/aoms/1177706203) establish convex expectation bounds. [Puccetti and Wang (2015), §3.1](https://doi.org/10.1214/15-STS525) review two-variable extremal dependence. These sources account for the scalar chord and opposite quantile arguments.

### Second check — unequal tolerances, minimum power and physical limitations

The second search used *angular errors optimal polarizer cascade*, *worst-case misalignment minimax spacing*, *alternating corner orthogonal projection products*, *guaranteed minimum transmission* and *finite extinction retardance*. We checked for a simultaneous extremal law across a stack and for a worst-assembly result separate from an expected-loss result.

- [Del Hoyo et al. (2025)](https://doi.org/10.1016/j.measurement.2025.118190) distinguish leakage from retardance. [Component data for stock 12-649](https://www.edmundoptics.com/p/25mm-dia-protective-overcoat-wire-grid-polarizer/42840/) inform scale only. Neither supplies a joint mounting-error distribution.
- [The laboratory source and refit](08-polarizer-stacks/SWEEP.md) concern an angular scan with fixed crossed endpoints. We found no measured count series with enough alignment information to validate the robust count choice. The three fits impose the ideal period.

**What remains to compare.** The proposed combination consists of a sharp simultaneous expectation bound, optimal nonuniform gaps, a count bound and a separate two-configuration theorem for the minimum at homogeneous radii. Unequal radii can defeat that simplification. See the [proof and counterexample](08-polarizer-stacks/FLOOR.md) and [numerical certificates](08-polarizer-stacks/RIGOROUS.md). We did not locate the combination in the sources inspected. More general robust design literature could contain equivalent results under other terminology.

## Reproduction

[Run the two suites](verify-fourth.py) from the mathematics directory with `python3 -B verify-fourth.py`. The two optional source checks are documented separately. Neither test execution nor a second search certifies a mathematical proof or establishes priority.
