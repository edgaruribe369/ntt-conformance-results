# What earlier matrix and coding work already establishes

**Working paper 20 · 23 December 2026**

A writer-by-reader table records the outcomes of completed interoperability tests. The question is which counts suffice to reconstruct every route if some reports go missing. In the systematic comparison the row and column totals are trusted and always available. The separate 28-report construction allows losses among the margin reports too. A rectangle is any chosen writer subset crossed with any chosen reader subset. Each included observation contributes one. An erasure has a known location.

The two searches below started with different terms. The first looked for the test and storage operation. The second removed the application vocabulary and searched for equivalent constraints on a matrix or family of sets. A missing match in these searches cannot establish priority.

## Pass 1 · Interoperability, checksums and lost reports

Search terms included cross-language encryption tests, evaluation consistency, checksum matrices, algorithm-based fault tolerance, erasure patterns in product codes, flat XOR erasure codes and recovery schedules.

### Testing scope

[Google Tink's consistency specification](https://developers.google.com/tink/design/consistency) distinguishes creation of a primitive from its behavior after creation. Its [cross-language test suite](https://github.com/tink-crypto/tink-cross-lang-tests) is a direct precedent for testing data exchange between language interfaces. The present study uses the route outcomes as inputs to a separate reporting problem. Multiple interfaces can share an underlying provider. There is no reason to count each interface as an independent implementation.

[NIST's block cipher mode validation program](https://csrc.nist.gov/projects/cryptographic-algorithm-validation-program/cavp-testing-block-cipher-modes) describes GCM testing requirements and separates informal vector checks from formal validation. A successful local round trip only establishes what happened on the tested inputs. The application can still reject readable records under its own version policy.

### What can be recovered

| Primary work | Established idea | Consequence for the present study |
|---|---|---|
| [Huang and Abraham, *Algorithm-Based Fault Tolerance for Matrix Operations* (1984), definitions 4.1–4.3](https://people.bordeaux.inria.fr/gaupy/ressources/teachings/2019/algo_hpc/articles-2019/abft.pdf) | Row, column and full checksum matrices introduce arithmetic redundancy during matrix operations. | Exact row and column sums are classical. Here a monitor already has the sums. The cost of the additional reports depends on that assumption. |
| [Greenan, Li and Wylie, *Flat XOR-based erasure codes in storage systems* (2010)](https://msstconference.org/MSST-history/2010/Papers/MSST/Greenan.pdf) | Store data alongside subset parities, design for two or three disk failures and evaluate larger failure patterns. | There is close precedent for the systematic design and the distinction between guaranteed recovery and recovery on selected larger loss patterns. A subset here must factor into writer and reader sets. The arithmetic is integer addition. |
| [Gopalan, Hu, Kopparty, Saraf, Wang and Yekhanin, *Maximally Recoverable Codes for Grid-like Topologies* (2016), equations 1–3 and Lemma 16](https://arxiv.org/pdf/1605.05412) | Row, column and global constraints jointly determine which erasures are correctable in a grid topology. | Global constraints in that model have general coefficients. In this study a query uses unit coefficients on a rectangle and can itself be erased. The requirement concerns a prescribed number of losses. Maximal recoverability concerns all correctable patterns for a topology. |

The nearest internal precedents are [Paper 12](../12-quorum-risk/README.md) on extra linear readings beyond a baseline, [Paper 15](../15-joint-telemetry/README.md) on the consequences of losing alignment, and [Paper 19](../19-repeat-audits/README.md) on retaining just enough information to rank two strategies. Reconstructing an entire table is a stronger task than deciding a single preselected policy. For a known deployment gate, recording that decision directly may be cheaper.

## Pass 2 · Equivalent matrix and set-system problems

Search terms included systematic Khatri–Rao generator matrices, rank-one coded matrix multiplication, erasure-robust frames, separating systems, Boolean OR codes, partition-free families and minimum odd-weight check columns.

### Rank-one measurements

With margins fixed, a change to the table has a free interior of dimension $d=(w-1)(r-1)$. If $a,b$ are the two indicator vectors of a rectangle, its response to an interior perturbation $D$ is

$$
(a_{1:w-1}-a_w\mathbf 1)^T D (b_{1:r-1}-b_r\mathbf 1).
$$

Each factor has one sign. Up to an overall sign this is an unweighted rectangle on the interior. When the margins can be lost, work on the full table and use $a^T D b$ with the full-sized perturbation. In both cases flattening gives a Kronecker product row. Stacking these rows produces the transpose of a columnwise Khatri–Rao product. This identifies several close precedents.

- [Alexeev, Cahill and Mixon, *Full Spark Frames* (2012)](https://arxiv.org/abs/1110.3548) study systems where every dimension-sized subcollection spans. For $d+e$ readings in dimension $d$, this property is exactly the rank target for tolerating any $e$ erased readings. With more than $d+e$ readings it is stronger than necessary.
- [Subramaniam, Heidarzadeh and Narayanan, *Random Khatri-Rao-Product Codes for Numerically-Stable Distributed Matrix Multiplication* (2019), equations 3–4 and 15–16](https://arxiv.org/pdf/1907.05965) give both systematic and nonsystematic factored encoders that are maximum distance separable almost surely. Their continuous random coefficients are crucial to the comparison. An almost-sure statement for that distribution does not certify a matrix made of indicator vectors.
- [Pradhan, Heidarzadeh and Narayanan, *Factored LT and Factored Raptor Codes for Large-Scale Distributed Matrix Multiplication* (2019), equation 2](https://arxiv.org/pdf/1907.11018) select a subset on each axis and use random Gaussian coefficients on that support. [Ji, Heidarzadeh and Narayanan (2022)](https://arxiv.org/abs/2205.06162) examine sparse random Khatri–Rao products and the probability of deficient rank among received rows. Rectangular support and sparse factored measurements both have precedents.

### Systematic checks and the role of the arithmetic

Suppose the $d$ interior cells are retained individually along with $p$ rectangle sums. Write $P$ for the $p$ by $d$ incidence matrix of those sums. The check matrix for the joint report is $[P\mid -I_p]$. Changing the signs of the identity columns leaves column independence unchanged.

**Two lost readings.** Every pair of columns must be independent for unrestricted linear recovery. Two nonzero binary columns are proportional exactly when equal. The identity block reserves the singleton supports. Thus $d\le 2^p-1-p$, the familiar counting argument behind [Hamming's 1950 construction](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x). Reaching the bound under an added shape constraint requires a construction.

The cell in position $(i,j)$ has signature $A_i\cap B_j$, where $A_i$ lists checks selecting writer $i$ and $B_j$ lists those selecting reader $j$. Taking complements changes these intersections to unions. This is a restricted version of the separation problem in [Dyachkov, Polyanskii, Shchukin and Vorobyev, *Separable Codes for the Symmetric Multiple-Access Channel* (2018)](https://arxiv.org/abs/1701.06085). Here only pairs drawn from opposite codebooks must be distinguished. The original signatures must also avoid weight zero and one. [Bollobás and Scott, *On separating systems*](https://people.maths.ox.ac.uk/~scott/Papers/separating.pdf) give the broader separating-family context.

**Three lost readings.** [Hsiao's odd-weight-column codes (1970)](https://doi.org/10.1147/rd.144.0395) give a familiar sufficient construction over binary arithmetic. For ordinary rational elimination, three distinct nonzero binary columns are dependent exactly when one support is the disjoint union of the other two. To see this, a dependence must have coefficients of both signs. Move the single term of one sign to the other side and normalize its coefficient to one. The two remaining supports have union equal to the single support. Both must have exclusive entries, or one would equal the union. Those exclusive entries force both coefficients to be one, which rules out an intersection.

This forbidden configuration is the partition-free condition studied by [Frankl and Kupavskii, *Partition-free families of sets* (2017)](https://arxiv.org/abs/1706.00215). Their unrestricted extremal theorem does not enforce the identity columns and the factorization $A_i\cap B_j$. The arithmetic matters even for three columns. The binary columns 110, 101 and 011 sum to zero modulo two and have determinant of absolute value two over the rationals.

### Why a fourth missing reading is a different mathematical question

[Lindström, *On a Combinatorial Problem in Number Theory* (1965), equation 1.1](https://doi.org/10.4153/CMB-1965-034-2) asks for vectors whose sums with coefficients in a finite alphabet are all different. Taking that alphabet to be the possible route counts and those vectors to be the columns of the surviving measurement matrix gives exactly the question of unique recovery throughout the count box. Finite-alphabet injectivity below full column rank is therefore a classical problem.

For the 28-by-25 matrix, if every 25-row minor is nonzero, removing four reports leaves a one-dimensional nullspace. Its integer vectors are the multiples of a single primitive direction $u$. A collision anywhere in the box $[0,B]^{25}$ is possible precisely when every entry of $u$ has magnitude at most $B$, since its positive and negative parts are then two admissible tables. For one observed table, the stronger test asks whether a nonzero step in either direction still fits. This distinguishes a guarantee for all inputs from a finding about a particular experiment.

## What would narrow the contribution

The prior literature already supplies cross-language testing, checksum matrices, parity checks, erasure bounds, factored generator rows and separating-family arguments. The narrower question concerns the exact cost of **unit-weight rectangles under a specified margin and erasure contract**. A previous result giving the same finite parameters or a construction under equivalent hypotheses would reduce the contribution to the application, reproducible certificates and implementation.

Two qualifications apply when comparing results.

1. A count of reports does not control the number of bytes, the number of updates per test or the number of independent failure domains. A rectangle total may require a wider counter than an individual route.
2. Full rank suffices for exact reconstruction from consistent integer readings. A rank defect by itself proves ambiguity in the unrestricted linear model. For a fixed finite table capacity and given margins, the proof of ambiguity needs two feasible tables or an equivalent bounded witness. In particular, a table of zero failures may already be forced by its margins.
