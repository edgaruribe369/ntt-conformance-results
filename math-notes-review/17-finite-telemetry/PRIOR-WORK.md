# What survives a change of arithmetic or a restriction of support?

23 December 2026 · Literature and evidence review for Working Paper 17

The question is whether a dashboard can reproduce a specified set of deadline counts from aligned lower-dimensional reports. Two searches covered the arithmetic of the measurement matrix and its use in counting systems. Two further searches focused on reconstruction of sparse nonnegative tables. The searches were targeted comparisons with earlier results. They cannot rule out equivalent theorems under other names.

## What changes from the earlier papers?

[Paper 12](../12-quorum-risk/main.pdf) asks which linear observations determine a family of decisions. [Paper 15](../15-joint-telemetry/main.pdf) specializes this question to timing profiles on a finite grid. For a fixed phase partition it derives a common space of changes invisible to all proper margins. It also gives an interpolation bound for small rounding errors. Two additional questions matter in an implementation.

- **Arithmetic.** If readings are stored as residues, when is an omitted count determined in the counter's arithmetic? A matrix of full rank over the rationals can lose information at the counter modulus.
- **Observed support.** When a particular set of nonnegative margins has already been recorded, how many distinct joint tables remain possible? A dimension computed uniformly over all input laws can greatly overstate the ambiguity of one report.

These questions require separate assumptions. The second calculation below uses exact aligned margins, including genuine zero counts. A wrapped zero cannot be used as evidence that a line is empty.

## Arithmetic and measurement systems

### First pass — integer interpolation, balanced residues and Smith factors

Searches covered integer-valued polynomials, simultaneous prime orderings, normalized Vandermonde products, almost uniform distribution modulo prime powers, universal sampling sets, Pascal minors and Smith normal form.

1. [Bhargava (1997)](https://doi.org/10.1515/crll.1997.490.101) develops prime orderings and polynomial functions on subsets of Dedekind rings. [Volkov and Petrov, Lemma 1](https://arxiv.org/pdf/1108.3212) characterize minimal interpolation test sets via almost equal residue-class sizes. [Byszewski, Frączyk and Szumowicz, Proposition 2.1 and Lemma 2.5](https://arxiv.org/pdf/1506.02696) give the local condition and relate the valuation of a product of differences to factorials. The local form matters here because the primes of interest divide the counter modulus.
2. [Osgood, Siripuram and Wu, Lemma 2 and Theorem 4](https://arxiv.org/pdf/1204.0992) obtain the same normalized product of differences and residue balance in a Fourier sampling problem of prime-power length. Their measurements and target space differ from a cumulative histogram. The arithmetic argument has direct precedent.
3. [Stanley, Theorem 2.4](https://math.mit.edu/~rstan/papers/snf_survey.pdf) gives the standard relation between products of Smith factors and greatest common divisors of minors. Unimodular changes of coordinates stay invertible modulo any integer. For each nonzero Smith factor $s$ the corresponding scalar congruence has $\gcd(s,m)$ solutions when consistent, and each free input coordinate has $m$ possibilities. This counts solutions of the modular system. Nonnegativity, a finite window total or additional side information can exclude some of them.

For $h$ omitted ticks $t_1<\cdots<t_h$, the determinant of the square moment matrix with rows $j=0,\ldots,h-1$ and entries $\binom{t_i}{j}$ equals

$$
\frac{\prod_{i<k}(t_k-t_i)}{\prod_{j=0}^{h-1} j!}.
$$

The formula follows by changing polynomial bases. The valuation counts pairs in common residue classes at every prime power and subtracts the corresponding count for consecutive integers. At each power, distributing the ticks as evenly as possible minimizes the number of pairs. Thus the criterion for a unit determinant modulo $m$ follows from the classical balance test for **every** prime dividing $m$. It tests powers beyond the exponent appearing in $m$ when necessary. Compute the integer binomial coefficients before reducing them. Dividing by $j!$ inside the modular ring can be undefined.

In [Paper 15's worked example](../15-joint-telemetry/main.pdf), ticks 3, 17 and 32 give determinant $14\cdot29\cdot15/2=3045=3\cdot5\cdot7\cdot29$. This minor is invertible for every binary word width. It fails the square-matrix test modulo 3 even though it gives a unique rational answer. These statements by themselves establish neither ambiguity for the actual trace nor a loss of absolute counts at any particular sample size.

### Second pass — counter overflow, histogram recovery and reporting windows

Searches combined network measurement, modular counters, overflows, exact reconstruction, grouped or missing labels, summary data, cumulative histograms, aggregate timing and incomplete projections.

- [Faloutsos, Jagadish and Sidiropoulos (1997)](https://www.vldb.org/conf/1997/P036.PDF) examine recovering information from summary data. [Hajdu and Tijdeman, Theorem 1](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf) analyze arrays with zero line sums via switching components. Their [higher-dimensional discussion](https://math.unideb.hu/sites/default/files/inline-files/dtbook.pdf) provides background for the integer differences of joint tables.
- [Lu, Montanari and Prabhakar](https://web.stanford.edu/~balaji/papers/08counterbraidsCONF2.pdf) study compact flow counting and sharing overflow storage. [Lu and Prabhakar](https://web.stanford.edu/~balaji/papers/09robustcounting.pdf) examine errors from missing flow labels. Their techniques address measurement cost and incomplete information in a different observation model. They supply practical precedents for comparing memory and decoding assumptions.
- [RFC 2578, Sections 7.1.6 and 7.1.10](https://www.rfc-editor.org/rfc/rfc2578.html#section-7.1.6) define wraparound and discuss discontinuities for specific management counter types. The [OpenTelemetry metrics model](https://opentelemetry.io/docs/specs/otel/metrics/data-model/) distinguishes delta and cumulative populations and describes resets, gaps and overlapping writers. Neither source implies that an ordinary histogram exporter implements this paper's modular measurement scheme.

**Transfer across policies.** Paper 15's common residual profile is multiplied by a signed coefficient depending on the policy. Dividing by any nonzero coefficient over the rationals is valid. Over a residue ring a nonunit can hide information. For a common unrestricted scalar $z$, observing $az$ modulo $m$ determines $cz$ for every $z$ precisely when $\gcd(a,m)$ divides $c$. This follows from containment of the two scalar kernels. With multiple readings, the inclusion must hold for the actual observation and target matrices together. A single scalar test does not cover unrelated phase partitions. General kernel containment and Smith reduction are established methods.

**Finite windows.** If the count belongs to $[0,N]$ and $N<m$, its residue identifies its value. A tighter known interval of width less than $m$ works too. A wider interval can still admit a unique joint solution once the other measurements are enforced. The direct count of one fixed deadline is an important baseline. Compare total stored bits, including margins, window identifiers and any evidence needed to rule out resets. A modular identity cannot certify that multiple exporters observed the same events.

## Sparse tables and forced cells

### First pass — statistical disclosure and nonnegative uniqueness

The search terms included fixed marginal totals, sharp cell bounds, integer contingency tables, structural and sampling zeros, sparse support, and uniqueness given all lower-dimensional tables.

- [Dobra and Fienberg](https://www.stat.cmu.edu/tr/tr734/tr734.html) study how fixed margins bound possible cell counts. Their [generalised shuttle algorithm](https://www.cambridge.org/core/books/abs/algebraic-and-geometric-methods-in-statistics/generalised-shuttle-algorithm/0296B48F3602A846433BAD5E4B39EB9C) treats computation of bounds for high-dimensional tables. Exact knowledge of a cell follows if its admissible lower and upper bounds coincide.
- [Dobra, Fienberg, Rinaldo, Slavković and Zhou, Proposition 2.1](https://arinaldo.github.io/papers/IMA_final.pdf) discuss sets of cells forced to zero by the margins, including cases where the pattern is more informative than checking individual zero totals. Nonnegativity can be decisive even when many signed perturbations preserve all reported sums.

This literature already identifies the central disclosure concern. Omitting the full joint histogram can leave some or all of its entries determined. A uniquely determined **aggregate table** does not specify an ordering of events or assign timestamps or identities to rows.

### Second pass — support reduction and iterative elimination

The second search changed terminology to sparse tomography, nonnegative linear systems, zero projections, degree-one equations, singleton checks and peeling.

- [Petra and Schnörr, Definition 5.1 and Proposition 5.1](https://arxiv.org/pdf/1208.5894) reduce a nonnegative reconstruction problem to the cells consistent with the nonzero projections. This is a close precedent for screening candidates by all positive line sums.
- [Eftekhari et al.](https://arxiv.org/pdf/1104.0224) give zero and degree-one verification rules in compressed sensing. Here nonnegative counts and unit coefficients make those two rules deterministic. Distributional assumptions used for other signal models or more elaborate rules are unnecessary.

A line with exact residual zero forces each remaining cell there to zero. A line containing one remaining candidate fixes its value to the residual. Subtract that value from every incident line. These operations preserve every feasible table. If all cells are fixed and the totals check out, the solution is unique. An unresolved remainder merely leaves the test inconclusive. It does not prove that two tables or even two deadline totals are possible.

### Independent arithmetic on the original timing experiment

An independent calculation used only the synthetic [Paper 15 observations](../15-joint-telemetry/observations.csv), taking recorded passes 4 through 23 and flooring the four component times separately in 25,000-nanosecond units. The full table was used to construct the four sets of exact margins and later to compare the output. The reconstruction used those margins alone.

| Step | Result |
|---|---|
| Recorded evaluation set | 1,920 local authorized restores |
| Grid | $3\times3\times13\times21=2,457$ cells |
| Positive lines in the four reports | $166+123+45+37=371$ |
| Candidates incident only to positive lines | 173 |
| First simultaneous singleton pass | 170 cells containing 1,777 observations |
| Second simultaneous singleton pass | Three cells containing 143 observations in total, including one zero cell |
| Final comparison | All 172 occupied cells and their counts agree |

Choose one witnessing singleton line for each candidate. These lines are distinct because a line used at one step has no remaining unknown cells after that step. Ordered by removal round, the resulting square submatrix on the 173 candidates is triangular with diagonal entries one. This supplies a certificate of full column rank on the **restricted** support. The initial exclusion of impossible cells relied on exact nonnegative totals. The triangular calculation alone does not justify treating a modular zero as an empty line.

Paper 15's 33-counter lower bound concerns a design required to work for every joint law on the grid. For this particular report no additional deadline readings are needed to determine the joint histogram. That conclusion follows from these margins and does not change the earlier dimension calculation. The result does not recover the original nanosecond values, request order or links between individual records, and says nothing about encryption strength.

## What merits further testing

The prior results cover the basic determinant criterion, Smith reduction, sparse support reduction and iterative singleton checks. The contribution to evaluate is their combination in an explicit test for a specified set of recovery decisions. It should report separately what can be certified from exact margins, what is recoverable only modulo a counter width, and what remains ambiguous after imposing the window total. A prospective test should fix the time grid and reporting rules before collection, use a second system, price all metadata and compare a direct deadline counter. If the aggregate is meant to conceal correlations, test the proposed release on synthetic workloads before sharing it. Neither a stalled elimination procedure nor the absence of a known reconstruction is a privacy guarantee.

The review used public literature and synthetic operational measurements. It establishes no claim of first discovery or external replication.
## The exact size of an additive quota report

The leading result concerns **fixed additive generators**, a deterministic zero-error decision, no auxiliary success total and all integer inputs in a known box. A decoder may be nonlinear. The operator can retract a report by group inversion. Removing those restrictions changes the question.

**First pass on the predicate and computational model.** Searches covered modular-update streaming, deterministic linear sketches, simultaneous thresholds, all coordinates positive, AND computation and commutative groups. [Hosseini, Lovett and Yaroslavtsev](https://arxiv.org/abs/1809.09063) relate streaming and linear sketching under modular updates. [Kowshik and Kumar](https://arxiv.org/abs/1105.1242) analyze optimal distributed computation of symmetric Boolean functions. Their block communication cost for AND has a related logarithm, under different message rules. When each quota equals its maximum the result reduces to the elementary distinct partial sums argument in Section 9 of the paper. Neither this boundary case nor the ability to encode it by a single total is a priority claim.

**Second pass on equivalent mathematical formulations.** Searches covered zero-sum sequences, tilings by integer translates, products of intervals with one additional segment, restricted differences and determinant formulas. For all quotas one, the matrix of the construction is the Gram matrix of repeated unit columns and a column of ones. [Dall and Pfeifle](https://arxiv.org/abs/1404.3876) give relevant volume and tiling results for unimodular configurations. For varying quotas the update need not even be symmetric. The lower bound uses distinguishable inputs in the given box. The upper bound verifies the predicate on the whole box and provides an explicit quotient encoder.

A targeted search did not locate the full unequal-limit, unequal-quota statement with this reporting model. That observation does not establish novelty. The best further test is a specialist review of the exact lower bound and encoder against the literature on additive computation, integer matrix quotients and restricted differences. The size formula, the fact that every passing vector has a distinct state, and the construction should be assessed together.

The coarsening example uses a familiar binary contingency-table move. Its specific purpose is to exhibit how the same simple decision can cost one bit after trusted evaluation but require a group with at least $L+1$ states when the transition is additive. The low-bit design is a constrained variant of a [minimum test set](https://doi.org/10.1137/0906067). It assigns several nested precisions to the same feature. The tests in this paper do not establish new general algorithms for test selection.
