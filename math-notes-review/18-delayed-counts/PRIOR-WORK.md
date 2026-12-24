# Prior work on delayed decisions and binary counters

23 December 2026 · Two targeted literature searches · Working notes for external review

**What appears worth reviewing.** The strongest candidates are the exact binary counter costs for two specified quota families. The result on delayed evidence is best presented as an application of established theory with a quantitative shortfall certificate. No claim of publication priority follows from these searches.

[Paper 17](../17-finite-telemetry/main.pdf) established the unconstrained additive quota model used here. [Its companion](../17-finite-telemetry/live/main.pdf) gave an extra-bit example for a trusted total, a three-class family with one factor equal to three, and a decision rule for an interval total with final residues. The present questions concern a broader arithmetic family, the cost without an external total, and unresolved slots constrained by several reports.

## Pass one · Search by operational question

The first pass looked for out-of-order monitoring, late validation, certain answers, aggregate count bounds, distributed threshold computation and modular streaming. The comparison unit matters. A minimum number of transmitted bits over a block and a minimum number of reusable accumulator states are different quantities.

| Earlier study | What carries over and what changes |
|---|---|
| T. Akidau et al., [The Dataflow Model](https://www.vldb.org/pvldb/vol8/p1792-Akidau.pdf), 2015 | Event time, triggering and corrections already have a mature treatment. Here a finite manifest fixes which slots could still change the result. Waiting a specified time alone cannot prove that a slot failed. |
| D. Basin, F. Klaedtke and E. Zălinescu, [Runtime Verification over Out-of-order Streams](https://arxiv.org/abs/1909.11593), 2019 | Their three-valued semantics handles delayed, reordered and lost observations. A pending verdict has clear precedent. We separately flag mutually inconsistent reports when no completion exists. |
| L. Libkin, [How to Define Certain Answers](https://ijcai.org/proceedings/2015/609), 2015, and M. Arenas et al., [Scalar Aggregation in Inconsistent Databases](https://cse.buffalo.edu/~chomicki/papers-tcs03.pdf), 2003 | Possible completions and extrema across database repairs motivate the decision semantics. In this experiment the alternatives are assignments of missing binary outcomes within fixed bounds. We do not repair contradictory observations. |
| I. Sharfman, A. Schuster and D. Keren, [A Geometric Approach to Monitoring Threshold Functions over Distributed Data Streams](https://doi.org/10.1145/1292609.1292613), 2007 | Local constraints can suppress updates that leave a global threshold unchanged. This paper asks what follows from evidence already received. A claim of minimum communication would require a separate protocol comparison. |
| H. Kowshik and P. R. Kumar, [Optimal Computation of Symmetric Boolean Functions in Collocated Networks](https://arxiv.org/abs/1105.1242), and K. Hosseini, S. Lovett and G. Yaroslavtsev, [Optimality of Linear Sketching under Modular Updates](https://arxiv.org/abs/1809.09063) | The former studies block communication for Boolean functions. The latter relates streaming algorithms and linear sketches under modular updates. Here each class has a fixed additive change, every legal final count requires an exact decision, and counter widths must sum to a specified bit budget. Binary input updates alone do not impose that output restriction. |

## Pass two · Search by equivalent mathematics

The second pass used different terms. For the missing data it searched capacitated integer matrices, contingency tables, bounded margins and minimum deficiency. For the counters it searched cyclic group progressions, near-factorizations, discrete chairs, L-shaped tiles and lattice packings with one spare state.

### Integer completions

- **Direct antecedent.** D. R. Fulkerson, [A Network-Flow Feasibility Theorem and Combinatorial Applications](https://doi.org/10.4153/CJM-1959-045-1), 1959, §4, Theorem 3, explicitly addresses nonnegative matrices with cell capacities and bounded row and column sums. The circulation formulation also handles a lower and upper bound on the grand total through a return arc. Integer feasibility and the cut method are classical.
- A. Dobra and S. E. Fienberg, [Bounds for cell entries in contingency tables induced by fixed marginal totals](https://sites.stat.washington.edu/adobra/Files/Papers/sju00499.pdf), 2001, derive sharp cell bounds from overlapping marginal information. A quota for each class poses a simultaneous question. The best separate outcomes for two classes can require the same scarce worker capacity. Cellwise extrema need not be attainable together.
- R. P. Anstee, [Minimum vertex weighted deficiency of (g,f)-factors](https://doi.org/10.1016/0166-218X(93)90235-G), 1993, already minimizes penalties for violations of degree intervals. The specific calculation to compare here is the reduced cut expression for the minimum sum of class shortages with hard worker, class and grand-total intervals. The [flow checks](flow.py) compare it against enumeration and return actual completing matrices. A third family of arbitrary overlapping constraints would require a new integrality argument.

### Counter arithmetic

- D. de Caen, D. A. Gregory, I. G. Hughes and D. L. Kreher, [Near-factors of finite groups](https://combinatorialpress.com/ars-articles/volume-029-ars-articles/near-factors-of-finite-groups/), 1990, establish that each near-factor generates the group. If the rectangle of labels has exactly one missing group element, translate one factor so the hole is zero. Keeping the other progression anchored at zero forces a cyclic group. D. L. Kreher, W. J. Martin and D. R. Stinson, [Uniqueness and explicit computation of mates in near-factorizations](https://doi.org/10.1007/s10801-026-01542-7), Theorem 1.5, prove uniqueness of the partner for a fixed factor and normalized hole. These facts explain the rigidity of the rectangle. A quota proof must still exclude identification of opposite decisions elsewhere in the box.
- S. Buzaglo and T. Etzion, [Tilings with n-Dimensional Chairs and their Applications to Asymmetric Codes](https://arxiv.org/abs/1204.4204), Theorems 7 and 9, give a cyclic construction under unit conditions and a general lattice tiling. The two-class witness shape here is, up to reflection, an $a$ by $5$ box missing an $(a-s)$ by $2$ corner. Its area is $D=3a+2s$. An exact tiling at index $D$ has a direct precedent. Packing it at the next power of two, especially at index $D+1$, imposes a different constraint.

### Information visible in the service experiment

The [worker capacities](model.py) admit 16, 32 and 9 possible rows. Enumerating the triples from zero to each capacity, the unrestricted residue report alone separates 16, 28 and 4 local possibilities respectively. The corresponding counts for the wrapping counters are 16, 32 and 4. Combining the two-value band with either residue report distinguishes all rows at every worker. The band plus the total modulo four fixes the local total. The first count is at most three and known from its residue. For the first two workers any ambiguity of three in the second count would require a compensating difference of three in the third, which can change by at most one. The last worker has only the third class.

This matters when comparing to side-information coding, including N. Charpenay, M. Le Treust and A. Roumy, [Optimal Zero-Error Coding for Computing under Pairwise Shared Side Information](https://arxiv.org/abs/2211.03649). The capacities and the band are information at the collector. A small aggregate state does not imply that a worker's report hides its counts. A policy that ignores some packet types can also wait longer than a decoder using all available evidence.

## What would narrow the claims further?

A theorem classifying one-hole packings of this chair into finite abelian groups of power-of-two order could subsume the two-class result. An existing argument excluding the full set of forbidden equal-total differences for every permitted factorization of $2^k-1$ could subsume the extension with a trusted total. The targeted searches found the neighboring constructions above and did not establish priority for either statement. The [counter tests](binary.py) check finite instances. They cannot substitute for a general proof or a specialist literature review.

Measurements on one host establish behavior under the recorded schedule. A production guarantee would require evidence about report provenance, completeness, clock semantics, independent failure domains and the workload being certified.
