# Which page can still change the decision?

This supplement asks how to choose the next page once a classifier already has a valid interval for each class. The exact stopping rule and page summaries stay fixed. The two adaptive rules make different promises. One never fetches a page outside the global width prefix. The other limits the price of the certificate relative to a reader who knows every outcome.

## Reproduction

Use Python 3.11 or later in this directory with assertions enabled.

```sh
python3 -B routing.py --check -v
python3 -B routing.py --source /path/to/digits.csv.gz --check -v
```

The first command runs seven tests, including exhaustive subset comparisons on small generated instances. It checks the [saved routing trace](routing-trace.csv), cross-checks its global baseline against [digits-label.csv](digits-label.csv) and recomputes [all 36 summary rows](routing.csv). The second command also rebuilds all 3,564 traces. The [input, attribution, hash, split and limitations](DIGITS.md) are identical to the main study. The optional source is the [pinned digits file](https://github.com/scikit-learn/scikit-learn/blob/f159b78dc59f250cdde8fe391a21f0bc871960ad/sklearn/datasets/data/digits.csv.gz). Omit `--check` to regenerate the summary, plus the trace when a source is supplied.

## Model and two guarantees

Each page belongs to a single class. Before opening it, a reader knows an interval for its class mass and its positive read cost. Opening the page reveals a nested interval. Add intervals within each class to obtain lower and upper totals $L_c,U_c$. A certificate requires some $L_c$ to be strictly larger than every competing upper bound. Assume opening everything would certify. Ties or insufficient precision at that point trigger a failure in the code.

Fix a total order by decreasing initial interval width, then increasing page number. Restricting this order to each class gives a queue. A prefix certificate consists of an arbitrary prefix of each queue. Its cost is the sum of the page costs read. The order in which these prefixes are interleaved does not affect their final certificate.

Let $a$ maximize $L_a$, and let $b$ maximize $U_b$ among the other classes, using smaller class indices first on ties. If $L_a>U_b$, return $a$. Otherwise form a set $H$ of the first unread page of each of the two queues, omitting exhausted queues.

**Necessary intersection.** Every prefix certificate for the realized data intersects $H$. To see why, take the union of a hypothetical disjoint certificate with everything read so far. The union still certifies by nesting. The prefix constraint leaves classes $a$ and $b$ unchanged in this union. Class $a$ cannot beat $U_b$. Class $b$ cannot beat $U_a$ since $L_b\le L_a\le U_a$. Any other class $c$ has final lower bound at most its current $U_c\le U_b$. This contradicts certification. In particular $H$ is nonempty while unresolved. Each step removes a page, so either rule terminates in at most the number of pages.

**Pair rule.** Open the member of $H$ earliest in the global order. The global algorithm reads the entire order until certification. Its terminal prefix is itself a prefix certificate, so it contains at least one member of $H$. It must then contain the earliest member as well. Repeating this argument proves set inclusion on each instance. In particular the pair rule weakly improves global payload cost for any nonnegative prices. Its chosen sequence need not be an ordered subsequence. The comparison fixes the width order and the same starting intervals for both methods.

**Credit rule.** Assign each page a residual price initially equal to its cost. At every step take $d$ equal to the smallest residual in $H$ and subtract $d$ from each member. Read one page attaining that minimum, breaking ties by global order. Retain any unused credit on other pages. Let $D$ be the sum of all step increments $d$ and let $C_*$ be the least possible prefix certificate cost for the realized outcomes.

$$
C_{\rm credit}\le 2D\le 2C_*.
$$

Every prefix certificate pays for some member of every set $H$. Charging each increment to any such member costs at most its initial price across all steps, because residuals stay nonnegative. Thus $D\le C_*$. Every page opened by the credit rule has zero residual when opened. All charges, including charges to pages never opened, total at most $2D$ since $|H|\le 2$. This proves the claim. This is a direct use of the classical primal–dual charging argument. It applies to additive payload cost with a prescribed order within each class. It gives no factor relative to an oracle allowed to reorder a class arbitrarily.

Both methods sort once, then maintain queue positions and totals. With $P$ pages and $K$ classes, the comparison and routing cost after the summaries are available is $O(P\log P+KP)$ operations in the worst case. The credit rule keeps one additional price per page in this implementation. Recomputing priorities after each fetch can limit parallel requests. A reduction in bytes alone does not measure throughput.

## Why the promises cannot both hold in general

Use abstract mass intervals and unit page costs. Class A has one page $[4m-1,4m+1]$ and class B has $m$ pages $[0,4]$. Let all observations be exact upper endpoints. The width order puts all B pages first. The global and pair rules read all $m+1$ pages. The least-cost prefix certificate reads A alone. The credit rule reads the first B page and then A, attaining factor two.

This gap is unavoidable for a deterministic reader required to use no more reads than the global algorithm on **every** realization. Suppose it first deviates at step $j\le m$ on that upper-endpoint history. Consider an alternative realization in which A equals $4m-1$, B page $j$ equals zero, and all other B pages equal four. The previous answers are identical. Global stops at $j$ because B's upper total falls to $4m-4$. Reading A or a later B at that step leaves B's upper total at $4m$ and its lower total at most $4m-4$. The reader cannot certify. Thus uniform domination forces the original order along the upper-endpoint history, giving an unbounded ratio to the prefix oracle. The example concerns the general nested-interval model. It makes no claim that these particular endpoint patterns occur in the digits dataset.

Credit can also lose to the pair rule. Take A in $[4,6]$ with value 5 and two B pages in $[0,4]$ each with value 1. The pair rule takes the two B pages. Credit takes B, A, B. Strict inequality prevents stopping at equality after two reads.

## Offline oracle

The comparator can inspect every outcome without being charged for *planning*. It must pay for its chosen certificate. For the known full winner, try each possible winner prefix. Its resulting lower total sets a threshold. Every competing class must have its upper total strictly below that threshold. By monotonicity the shortest prefix reaching this condition is cheapest, and the classes decouple. Binary search on cumulative upper reductions implements the strict crossing. Minimize total pages and total cost separately over possible winner prefixes. To minimize pages without any queue restrictions, sort each class by realized gain, decreasing. Gain is a lower-bound increase for the winner or an upper-bound decrease for any rival. At fixed count the largest gains weakly dominate every other subset, proving this unrestricted page comparator. Costs varying across pages preclude the same argument for unrestricted byte cost.

## Measurements

Each of 297 held-out digit queries is reused at three page capacities and four temperatures. These 3,564 settings are paired workload comparisons, not independent statistical samples. Each page is label-pure. All methods use the sum-aware bounds, with 270 bytes of metadata charged for every page, plus 65 bytes per opened key. The full scan transfers 97,500 logical bytes. In the main experiment the global baseline is the `sum` rule. The `fixed` rule in that experiment uses a different initial order derived from the box alone.

| Rule | Mean keys | Mean cold bytes | Fewer / same / more keys vs global | Certified by quarter cap | Forced disagreements |
|---|---:|---:|---:|---:|---:|
| Global | 555.12 | 66,773 | 0 / 3,564 / 0 | 1,519 | 465 |
| Pair | 435.62 | 59,005 | 2,178 / 1,386 / 0 | 1,932 | 105 |
| Credit | 443.47 | 59,516 | 2,131 / 1,081 / 352 | 1,837 | 12 |

Across the grid, pair routing cuts key reads by 21.53% and cold bytes by about 11.63% relative to global. At capacity 32 and temperature 4,096, mean payload reads fall from 495.31 to 161.93 keys, bringing cold traffic to 24,026 bytes including 13,500 bytes of metadata. At the same capacity and temperature 64 the improvement is just 8.07 keys. Warmer models have different predictive behavior. Changing the routing order preserves the exact winner at fixed temperature.

A tail case demonstrates the value of the second rule. On query 120, capacity 8 and temperature 64, global and pair read 143 keys, credit reads 16 and the least-cost prefix certificate needs eight. The maximum observed credit ratio to positive prefix costs is 2. The corresponding pair ratio is 17.875. The average prefix oracle cost is 384.96 keys.

**Deadline caveat.** For the stress test only, those who lack a certificate after floor(P/4) pages must select the class with the largest accumulated lower mass on opened pages alone. Disagreement is with the full decision. Pair introduces five fallback disagreements where global had none, even though pair never reads extra keys for certification. One example is query 11 at capacity 32 and temperature 1,024, where the certified cost decreases from 1,230 to 1,140 keys. Exact agreement and fallback risk are separate criteria. Credit posts fewer total forced disagreements while certifying fewer cases by the cap than pair. The low disagreement count depends on this specific fallback and dataset.

**Trace definitions.** `any_pages` is the unrestricted oracle page count. `prefix_pages` and `prefix_keys` are separate minima. `credit_lb` records $D$ in key units. Each rule logs pages and keys until certification along with the forced-decision indicator. The summary reports the nearest-rank 95th percentile, metadata plus payload as cold bytes, and percentage saved relative to full scanning. Fewer, same and more refer to keys relative to global. Mean excess is the rule's mean key count above the least-cost prefix certificate.
