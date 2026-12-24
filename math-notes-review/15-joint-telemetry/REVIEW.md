# Independent review of the deadline counter calculation

23 December 2026 · Working notes on observability in a finite model. A separate AI reviewer checked the derivation against older results and ran finite comparisons. This is not external peer review.

## First search — what can marginal distributions determine?

Queries covered bounds for sums with fixed margins, overlapping marginals, discrete deadline probabilities, lower-order contingency tables, line projections and moment constraints.

- [Makarov, 1982](https://doi.org/10.1137/1126086) gives sharp bounds for a sum with two fixed marginals. [Zhang and Richardson](https://arxiv.org/abs/2405.08806) revisit sharpness and attainability, especially for discontinuous distributions. Separate deadlines can have different extremizing couplings. A bound at one deadline cannot be applied as though a single joint law attained the entire envelope.
- [Hajdu and Tijdeman, 2001, Theorem 1](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf) characterize zero line sums by a basis of translated switching components. Their [chapter on algebraic discrete tomography](https://math.unideb.hu/sites/default/files/inline-files/dtbook.pdf) extends the discussion to rectangular arrays in higher dimensions. [Stolk and Batenburg, 2010](https://homepages.cwi.nl/~kbatenbu/papers/stolkba_sidma_2010.pdf) analyze dependencies among complete projections. The adjacent-difference basis used here and dimension counts for full line projections have clear precedents.
- [Gessel and Viennot, 1985](https://sites.math.washington.edu/~billey/classes/561.fall.2019/past.articles/Gessel.Viennot.1985.pdf) give the nonvanishing criterion for binomial minors. The deadline rank for an ordinary sum also follows from elementary polynomial interpolation. [Paper 12](../12-quorum-risk/main.pdf) already gives the general rank increment for linear observations.

## Second search — which conclusions already follow from reliability theory?

Queries combined coherent systems, signed domination, order statistics, dependent component lifetimes, lattice polynomials, all proper margins, sums of stage completion times and minimum measurements of deadline distributions.

- [Dukhovny and Marichal, Theorem 3](https://arxiv.org/pdf/0712.0707) express distribution functions of lattice polynomials through indicator vectors at a common time. [Their dependent-component analysis](https://arxiv.org/abs/1104.2821) also treats the reliability of these systems. Identifying a gate with a Boolean function at a deadline is established theory.
- [Huseby, 2008, §3, Eq. (3.1)](https://webdoc.sub.gwdg.de/ebook/serien/e/uio_statistical_rr/02-08.pdf) identifies signed domination as the full-set coefficient of the multilinear expansion. It can vanish even when every component matters. The spanning-set identity below follows from the standard [Tutte polynomial](https://encyclopediaofmath.org/wiki/Tutte_polynomial) expansion.
- [Navarro and Rychlik, 2007](https://doi.org/10.1016/j.jmva.2005.09.003) give reliability bounds with exchangeable components. Their assumptions and target are different from counting additional threshold measurements over a full finite joint simplex.

These searches located the main ingredients. The narrower statement worth checking further is the common space of missing CDF information for several systems with the same sequential block partition and its projection on arbitrary subsets of deadlines. No priority claim follows from the search.

## Independent derivation

Use a common integer time unit, one coordinate for each component, support $0,\ldots,n_i$ with $n_i\ge1$, and every joint marginal obtained by deleting one coordinate. Every policy acts on the same input vector. A block uses a fixed monotone gate that fails with no arrivals and succeeds with all arrivals. Every coordinate belongs to just one block. Within a block the clocks start together. Add the resulting block durations in sequence. No independence assumption is needed.

One can split each coordinate space into a one-dimensional unit-mass line and its mass-zero subspace. Summing out a coordinate kills precisely the tensor terms carrying a zero-mass vector there. The intersection over all coordinates therefore has basis

$$
\bigotimes_i (e_{j_i}-e_{j_i+1}),\qquad 0\le j_i<n_i.
$$

Any such signed perturbation can be scaled in both directions around a strictly positive joint law. The dimension is a universal requirement for linear counters over real probabilities. It may overstate the need with special zero cells, a single observed report, or restricted families of laws.

For one block and a fixed threshold $u$, the indicator of arrival by $u$ changes on the adjacent pair only if $u=j_i$. If one coordinate does not change, summing against that contrast gives zero. If all indices equal $u$, the signed CDF is the coefficient

$$
\mu(g)=\sum_{S\subseteq B}(-1)^{|B|-|S|}g(S).
$$

The corresponding signed mass polynomial is $\mu(g)z^u(1-z)$. The component contrast factors over blocks. Hence convolution of the signed images is valid for a basis tensor, even though the original probability law need not factor.

Let $b$ count blocks and $M=\sum_B\min_{i\in B} n_i$. For a policy with nonzero coefficient product, summing the durations and then cumulating gives the whole difference space

$$
(1-z)^{b-1}\{H(z):\deg H\le M-b\}.
$$

Indeed the common indices within blocks can realize every sum from zero through $M-b$. Each nonzero policy on the same partition induces the same linear map on marginal-preserving contrasts up to its scalar product of coefficients. Concatenating full output curves therefore costs $M-b+1$ extra counters in total. If every product is zero, no extra counter is needed.

Equivalently the coefficient vector on indices $0,\ldots,M-1$ has zero moments of orders $0,\ldots,b-2$. The moment matrix on any subset of omitted indices is Vandermonde up to a triangular basis change, so its rank is the smaller of the omitted count and $b-1$. Subtract the dimension of vectors supported on those omissions to obtain the observed rank $\min(m,M-b+1)$ for $m$ distinct deadlines in that range. For several policies take the union of the queried deadlines **only over policies with nonzero product**. Deadlines at or above $M$ can have nonconstant probabilities, but those values are already determined by the proper margins.

### Checks on examples and limitations

- A $k$-of-$a$ gate has $\mu=(-1)^{a-k}\binom{a-1}{k-1}$ by alternating binomial summation. A spanning gate for $a$ storage rows of total rank $r$ has $\mu=(-1)^{a-r}T(1,0)$ by retaining only spanning sets in the rank expansion of the Tutte polynomial.
- The coherent gate $AB\lor BC\lor CD$ has four relevant inputs but zero top coefficient. Inclusion-exclusion cancels the degree-four terms. This checks the all-zero branch without requiring an irrelevant input.
- The dimension assumes a common partition. An adaptive choice of gate, a shared input in two blocks, sequential service that changes later delays, or altered bin widths needs a separate argument. Direct arithmetic on stage-bin indices describes an integer model. Binning a sum of raw durations gives a different quantity in general.
- The shared-space result applies only with the specified proper margins. They may cost much more than collecting just the target CDF. A nonzero policy with a small coefficient can also amplify error if used to infer a second policy with a large coefficient.

## Finite cross-check

A separate exact rational elimination experiment enumerated ten grids of blocks, with component ceilings given below. Square brackets group components launched together.

```
[2][3]        [1][2][3]     [1][2][1][2]   [2,3]       [1,2][2]
[2,2,2][2]    [1,2][1,2]    [2,1][2][2]    [1,1,1,1][2]   [2,2][2,2]
```

For each block we used every threshold gate and, for the four-input block, the zero-coefficient example above. For each cell, the gate completion time was obtained by sorting or taking the stated minimum of pairwise maxima. We appended CDF rows to the raw deletion-margin matrices for each policy and all policies together on each grid. All 25 individual and ten combined rank increments matched. We also evaluated 1,354 adjacent differences directly by alternating over corners. Exact elimination on the resulting rows matched the rank for every subset of deadlines from zero through the sum of the component ceilings minus one, across 2,912 policy and deadline-set combinations. The finite check complements the polynomial argument. It cannot certify external novelty, measurement quality or deployment assumptions.
## Follow-up comparisons for the recovery guarantee

We separately checked whether known checkpoint results already supply the stochastic conclusion in Section 9. The first search concerned bounded faults, adversarial timing, write attempts and finite execution. [Shin, Lin and Lee](https://rtcl.eecs.umich.edu/rtclweb/assets/publications/1987/shin1987optimal.pdf), [Zhang and Chakrabarty](https://doi.org/10.1109/DATE.2004.1269050) and [Benoit et al.](https://conferences.computer.org/sc-wpub/pdfs/SC-W2024-6oZmigAQfgJ1GhPL0yE3pS/555400a508/555400a508.pdf) give close checkpoint precedents. The [combined paper](../10-11-checkpoint-recovery/main.pdf) already solves the zero-delay game.

A second comparison looked for an equivalent stochastic argument under history-dependent laws. [Iyengar](https://doi.org/10.1287/moor.1040.0129) provides a general robust dynamic programming framework. Quantile coupling and convolution are established methods. The claim to examine is the exact separation for a specific exposed-write game. Its converse uses a branch choice forcing all incidents while guaranteeing the deterministic lower bound against controllers that observe previous delays. If simultaneous attainment of the delay envelope is disallowed, only the sufficiency argument transfers in general.

The data analysis also compared [Embrechts and Puccetti](https://doi.org/10.1016/j.jmva.2009.07.004) on overlapping marginals and [Li et al.](https://doi.org/10.1007/s00778-015-0398-x) on matrix support for workloads. Exact trace bounds, universal rank and prospective service promises concern three different sets of admissible inputs. The checks establish no claim of first discovery.
