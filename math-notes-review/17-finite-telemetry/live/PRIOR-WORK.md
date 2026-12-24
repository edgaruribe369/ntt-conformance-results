# What is the value of an independently known success total?

Research comparison for [Paper 17](../main.pdf) · 23 December 2026 · AI-assisted working notes pending independent review

**Scope.** The collector receives an exact, independently trusted total of validated successes from the same cohort as the class counters. It must determine whether each class meets its own quota. A single additive reporting rule must work for **every** legal total. The question is how many supplementary states are required when the total already exists.

The distinction matters for evaluation. Scheduled attempts, completed jobs and validated successes are different quantities. A manifest of 800 scheduled attempts supplies no exact total of validated successes. If the implementation has to compute and send that total, the cost belongs in the comparison.

## First pass · Additive reports, retraction and side information

Searches covered deterministic frequency sketches, finite abelian group updates, distributed monitoring of thresholds, mergeable summaries, exact function computation and side information at the decoder.

- P. K. Agarwal et al., [*Mergeable Summaries*](https://www.cs.ox.ac.uk/people/graham.cormode/pubs/html/AgarwalCormodeHuangPhillipsWeiYi13.html), study composition of partial reports, including approximate quantiles and heavy hitters. Their distinction between linear summaries and more general merge rules is important here. Two reports can combine correctly without admitting an inverse. A counter that saturates at its quota is one such example.
- Y. Li, H. L. Nguyễn and D. P. Woodruff, [*Turnstile Streaming Algorithms Might as Well Be Linear Sketches*](https://www.cs.cmu.edu/afs/cs/user/dwoodruf/www/lnw14b.pdf), compare streaming space and sketching space. K. Hosseini, S. Lovett and G. Yaroslavtsev, [*Optimality of Linear Sketching under Modular Updates*](https://arxiv.org/abs/1809.09063), analyze the relationship for modular update settings. These are structural results about computational models. They do not by themselves supply an exact state count for simultaneous heterogeneous quotas under externally known totals.
- N. Charpenay, M. Le Treust and A. Roumy, [*Optimal Zero-Error Coding for Computing under Pairwise Shared Side Information*](https://arxiv.org/abs/2211.03649), and [*Side Information Design in Zero-Error Coding for Computing*](https://www.mdpi.com/1099-4300/26/4/338), treat deterministic functions with information at the decoder. They provide close precedent for charging only the information that must still be sent. A block rate or an unrestricted encoding of the final answer is different from the minimum order of a fixed reversible report. If the encoder may decide the final predicate before sending it, a single flag suffices.

The comparison should distinguish three properties. A summary can merge, support retraction, or certify the desired decision. None of these properties alone establishes the other two.

## Second pass · Histograms, fixed sums and residue arithmetic

A second search used fixed-sum integer vectors, weak and bounded compositions, enumerative source encoding, histogram indexing, type coding and integer matrix quotients. The baseline changed from a general stream processor to an encoder that sees the completed data.

- T. M. Cover, [*Enumerative Source Encoding*](https://isl.stanford.edu/~cover/papers/transIT/0073cove.pdf), gives a general way to rank members of a finite set. For a fixed total $T$, the number of full class vectors in the box is the coefficient of $z^T$ in $\prod_i(1+z+\dots+z^{L_i})$. An enumerative encoder can rank that finite set. Addition of the resulting ranks generally does not implement merging of the underlying data.
- Y. A. Reznik, [*An Algorithm for Quantization of Discrete Probability Distributions*](https://www.reznik.org/papers/DCC11_quantization_of_distributions.pdf), discusses fixed-denominator types and their lexicographic enumeration. The normalized counts of a histogram with known positive total form exactly such a type. The useful comparison here is indexing a known vector, separate from quantization of an unknown distribution.
- R. P. Stanley, [*Smith Normal Form in Combinatorics*](https://math.mit.edu/~rstan/papers/snf_survey.pdf), reviews integer quotient structure. The rank-one determinant, the use of a group kernel and the fact that one full count can be removed when the sum is known are established tools.

For eight classes with limit 100 and quota 95, the following table gives a direct baseline. At totals of at least 760 the deficit $800-T$ fits into a single class. Thus the number of possible full vectors is $\binom{800-T+7}{7}$. The number of passing vectors is the coefficient of $z^{800-T}$ in $(1+z+\dots+z^5)^8$.

| Known success total | Full vectors | Bits to index all vectors at that total | Passing vectors |
|---:|---:|---:|---:|
| 760 | 62,891,499 | 26 | 1 |
| 780 | 888,030 | 20 | 135,954 |
| 795 | 792 | 10 | 792 |

At 795 the total alone certifies a pass. For a universal additive summary, a 19-bit supplemental budget remains meaningful because the same generators must work at the other totals too. A theorem for a code specialized to one prescribed total would require a different lower bound.

## What the comparison adds to Paper 17

Write $s_i=L_i-r_i+1$ and take $s_d$ smallest. For $i<d$, transmit $u_i=x_i\bmod s_i$. The largest legal count with residue $u_i$ is the unique one in $[r_i,L_i]$, say $a_i$. Test the candidate remaining count $T-\sum_{i<d}a_i$ against $[r_d,L_d]$. If any true count is smaller than its candidate, the last count would have to rise by at least $s_d$ to preserve the total. This makes a passing candidate incompatible with a hidden failure.

When $L_d\ge\sum_{i<d}(s_i-1)$, one can place all combinations of the first $d-1$ small digits in the same total by adjusting the last count. Any nonzero difference has at most one coordinate whose magnitude reaches its own $s_i$. The translated-witness argument of Paper 17 therefore gives a passing and a failing input with that same difference, in one orientation. Their totals agree with each other because their difference sums to zero. The translated pair may have a **different** total from the original pair. This is where uniformity over totals enters. The resulting supplemental order is $\prod_{i<d}s_i$.

This room condition is sufficient. Outside it, a residue construction can be wasteful. For limits $(3,1)$ and quotas $(1,1)$, the proposed construction uses three states. Two suffice by transmitting the second count exactly and using the total to find the first. At total two the points $(2,0)$ and $(1,1)$ force different outcomes, so the two states are necessary. More generally for two classes the unsafe nonzero equal-total differences have form $(k,-k)$ with $1\le |k|\le\min(L_1,L_2,\max(s_1,s_2)-1)$. The order of the difference of the two generators must exceed this bound. A single cyclic counter on the first class attains that order. This gives a check on any proposed extension to small boxes.

## The cost of carrying the total

For common $s_i=s$, a direct product of $d-1$ counters needs $s^{d-1}$ states. It matters whether the total is charged and how the fields are packed. For the eight-class example the figures are as follows.

| Resource model | Counted states or fields | Fixed-length bits |
|---|---:|---:|
| Supplement to an existing trusted total | $6^7=279{,}936$ | 19 |
| Total and supplement carried in separate fields | 801 values plus 279,936 values | 10 + 19 = 29 |
| Rectangular packing of the two fields | $801\cdot6^7=224{,}228{,}736$ | 28 |
| Only reachable joint states, ranked together | $766\cdot6^7=214{,}430{,}976$ | 28 |

The fourth row has a mathematical explanation. Fix the residues $u_i$ for $i<d$. Let $M_i=\lfloor(L_i-u_i)/s\rfloor$. All totals from $\sum u_i$ to $\sum u_i+L_d+s\sum M_i$ are possible, since the last count spans at least $s$ consecutive values. Summing these interval lengths over the residues and using $\sum_{u=0}^{s-1}\lfloor(L_i-u)/s\rfloor=r_i$ gives $s^{d-1}(s+\sum r_i)$. This is exactly the original optimal order of Paper 17.

There is also a direct equivalence on the legal box. Let $B=sI+r\mathbf 1^T$. If the difference of two legal vectors is $Bz$, the box forces $\sum_i z_i=0$ by the argument in Paper 17. Thus the totals agree and every difference is a multiple of $s$. Conversely, equal totals and the first $d-1$ equal residues force all differences to be multiples of $s$. Dividing the difference by $s$ gives an integer vector of sum zero, so the difference belongs to $B\mathbb Z^d$. Consequently the optimal quotient already determines the total on legal inputs. A packed rank should not be added as if it were an ordinary integer counter. For corrections outside the box, use the specified group operation.

## Review verdict and open checks

The two passes located prior results on all the main ingredients. I found no exact match in these sources for the stated **finite supplementary optimum with known successes, simultaneous quotas, one reversible encoder over the whole box and the specified room condition**. That is a narrow search outcome. The proof follows closely from Paper 17, so it is most defensible as a corollary with a measured implementation. A separate priority claim would require a broader search across bounded additive encodings and a specialist review.

A practical claim also requires evidence about where the total was validated, its consistency after a retraction, alignment with the class reports, and the overhead of serialization and reconciliation. The 19-bit figure alone gives no estimate of network traffic, memory footprint or end-to-end performance. On passing inputs the total and residues still identify every class count. Access to the internal report deserves separate consideration from access to the final flag.

## Additional checks on the stronger conclusions

Two additional comparisons looked for results beyond the width condition. A review of hexagonal anticodes located the maximal slices and counts in [Blackburn, Etzion, Martin and Paterson, Section III-B](https://arxiv.org/pdf/0811.3832). The three-class proof has to address a further possibility. A quota supplement can identify some pairs of failing points. The proof separately prices that case by the subgroup order.

The binary-counter question leads to [de Caen, Gregory, Hughes and Kreher, *Near-factors of finite groups*](https://combinatorialpress.com/article/ars/Volume%20029/volume-29-paper-7%20A.pdf) and [*Uniqueness and explicit computation of mates in near-factorizations*](https://doi.org/10.1007/s10801-026-01542-7). On the rectangular witness set, a candidate group of order $q$ must realize every element except one exactly once as a sum of two digits. Classical near-factorization theory already explains the restriction to a cyclic group in this case. The remaining issue is the additional pairs of opposite verdict outside the rectangle. The last two differences in Theorem 9 address those pairs.

The completed manuscript separates the supplemental order, the number of reachable pairs and the cost of binary addition. Theorem 7 compares per-total coefficient profiles for two class orders. Theorem 9 gives an infinite family where rounding the bit count fails for binary counters. These are the claims for a specialist to check first. This literature comparison does not establish priority or independent peer review. The service measurements use local synthetic records with a deliberately stale subset. [AWS Backup restore testing](https://docs.aws.amazon.com/aws-backup/latest/devguide/restore-testing.html) supplies context for separate validation. The experiment ran without a cloud account.
