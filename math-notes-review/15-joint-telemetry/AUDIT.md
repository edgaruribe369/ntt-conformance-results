# Independent finite checks for Paper 15

23 December 2026 · AI-assisted mathematical and computational review. The script is an independent route through the finite examples, with explicit comparisons to [profiles.py](profiles.py). The [analytical review](REVIEW.md) covers the fixed partition theorem and prior work. External review remains open.

Run `python3 -B audit.py` here with Python 3.11 or later and assertions enabled. No network calls or third-party packages are needed. The script reads the four CSV files and does not regenerate or overwrite the observations.

## Distinct calculations

| Question | Independent computation | Outcome |
|---|---|---|
| What is the rank after a marginal report? | Form indicator rows on all joint cells. Eliminate the original marginal rows over the rationals using integer operations. Append direct timing queries from order statistics or the zero-coefficient example. | 25 individual and 10 combined policy ranks matched. All 2,912 tests over deadline subsets matched, including deadlines above the informative range. Another 10,240 subsets mixing two policies agreed with the union-of-times formula. |
| What does one signed perturbation change? | Alternate the signs of the corners of every adjacent box and evaluate each deadline directly. | All 1,354 values matched the coefficient formula. |
| Can one policy recover another? | Test the published decoder against complete joint counts, varying the nonzero reference, the target, and the set of retained deadlines. | 288 reconstructions matched on the ten grids. Four additional curves matched for the two spanning rules below. |
| How much does regrouping cost? | Enumerate all nonempty families of distinct unordered two-block partitions on seven grids. Use a first-arrival rule on the block containing the first coordinate, and a last-arrival rule on the other. Eliminate the stacked query rows after removing all proper marginal rows. | 33,163 families matched the predicted rank. These are correlated tests on finite grids. |
| How much can input rounding grow? | Solve the binomial moment equations for each possible set of omitted columns. Sum absolute coefficients row by row, including the unit norm for direct readings. | The optimum, first minimizing pattern, tie count and worst norm matched every row of [rounding.csv](rounding.csv) across 24,283 designs. |
| Can the missing deadlines in the local trace be recovered without a signed representative? | Compute the first three binomial moments of a binned sum from proper histograms and solve three integer equations. | The omitted cumulative counts at indices 3, 17 and 32 were 935, 1,724 and 1,920. Every recovered value matched direct summation. |
| Do the reserve totals recompute? | Enumerate every candidate first checkpoint instead of searching for crossings. Pair unlinked times greedily at each deadline. Raise integer-encoded count polynomials to the required power with a base larger than any coefficient. | All 48 [conditional comparisons](admission.csv) matched, including the replay costs, three quantiles and two reserves. |

## Why the two-block rank holds

Use a common ceiling $n\ge 2$, so adjacent-difference indices range from $0$ to $n-1$. For one unordered bipartition, a basis of the restricted row space consists of the masks indexed by $s=0,\ldots,2n-2$. A mask selects contrast tuples that are constant on each block and whose two values sum to $s$. The cumulative rows span these masks by taking partial sums of successive differences, provided at least one product of top coefficients is nonzero for this partition.

Only the two endpoint masks are automatically shared. For an interior sum $s$ use the distinct block values $(0,s)$ when $1\le s\le n-1$, and $(s-n+1,n-1)$ when $n\le s\le 2n-3$. The two level sets then recover the unordered partition itself. This coordinate occurs in no other mask, even across the other partitions. Testing a dependence on these private coordinates first forces every interior coefficient to vanish. The two distinct endpoint masks are independent. This yields $2+K(2n-3)$ for $K\ge1$ contributing partitions. At $n=1$ both endpoint masks coincide and the extra dimension is one.

| Components | Common ceiling | Partitions in full family | Additional rank of full family |
|---:|---:|---:|---:|
| 2 | 2 | 1 | 3 |
| 3 | 2 | 3 | 5 |
| 3 | 4 | 3 | 17 |
| 4 | 2 | 7 | 9 |
| 4 | 3 | 7 | 23 |
| 4 | 4 | 7 | 37 |
| 5 | 2 | 15 | 17 |

## Storage and measured data checks

For the six binary row masks $C=(1,2,4,1,2,4)$ and $X=(1,2,4,3,5,6)$, explicitly listing subset sums tests the availability of three independent rows. The number of spanning subsets of sizes 3 through 6 is $(8,12,6,1)$ for C and $(16,15,6,1)$ for X. The top coefficients are $-1$ and $-6$. A separate calculation extracts them by finite differences of the diagonal reliability polynomial. Evaluating that polynomial on independent trial inputs is an algebraic convenience. The recovery workload itself requires no independence assumption. The script also checks all 45 threshold rules on one through nine inputs.

For a direct empirical decoder let $S$ be the sum of the four integer bins and $M$ the sum of their ceilings. Denote the cumulative count through deadline $t$ by $C_t$ and the sample size by $L$. Summing the binomial identity over observations gives

$$
\sum_{t=0}^{M-1}\binom{t}{j-1} C_t =
L\binom{M}{j}-\sum_{\text{observations}}\binom{S}{j}.
$$

For $1\le j\le3$, the expansion of $\binom{S}{j}$ into products of coordinate binomials always omits at least one coordinate. Each term therefore comes from a three-coordinate histogram. The program uses the joint rows to generate these histograms and check the final answer, then uses only the histograms and retained deadlines for decoding.

All timing calculations refer to the specified trace. The unlinked lower CDF can select different pairings at different deadlines. Its use for repeated delays in the reserve calculation requires a conditional envelope assumption. The tests do not certify that assumption for a new service, or that any single pairing attains the entire envelope.
