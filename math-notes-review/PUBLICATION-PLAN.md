# Three publication priorities for encrypted recovery

Edgar Uribe · Research and review plan · 23 December 2026

First establish that a retained image can still be restored. Then determine what a monitor must record to compare admissible recovery policies. Finally ask how much work fits under a hard time and write budget. Each decision requires different evidence.

The manuscripts are AI-assisted working papers. The three mathematical addenda below are proposed corollaries for review. The new [verification script](verify-flagship.py) checks finite instances independently of the earlier solvers. Neither priority nor external peer review is claimed.

## What the new manuscripts establish

- [Paper 16, Section 9](16-recovery-capacity/main.pdf) extends Addendum A. With fixed and movable purchases available, the archive reaches the 448-unit minimum at rate 128, or 64 with one date of reliable notice. At 112, advance notice saves eight units versus 160 when buying only movable credits. [Independent game and replay checks](16-recovery-capacity/mixed.py) · [Prior comparisons](16-recovery-capacity/PRIOR-WORK.md)
- [Paper 15, Sections 3–6](15-joint-telemetry/main.pdf) extends the rank approach of Paper 12 to sequential phases. The exact rank can stay fixed as more rules are added, then rise when the same requests are regrouped. This is a separate timing model. Its conditioning calculation leaves the quorum problem below open.
- [Paper 15, Section 9](15-joint-telemetry/main.pdf) connects the checkpoint result to a conditional probability of finishing on time. The paper shows why an unconditional timing histogram is insufficient. [Literature checks](15-joint-telemetry/REVIEW.md) · [Independent computations](15-joint-telemetry/AUDIT.md)

The per-paper research comparisons cover two passes over the relevant literature. For the addenda, we also checked incidence ranks against [Gottlieb](https://www.math.purdue.edu/~gottlieb/Bibliography/Incidence.pdf) and the [Babai–Frankl inclusion-matrix treatment](https://people.cs.uchicago.edu/~laci/babai-frankl-book2024.pdf), and compared the integer-quota question with finite fault-tolerant recovery and fixed-duration scheduling in the [checkpoint review](10-11-checkpoint-recovery/PRIOR-REVISION.md). The individual rank theorem and the integer summation techniques have established precedents. The additions narrow the research questions to the workload, the service model and exact integer ties.

## 1. Paper 13 · Encryption infrastructure

[The Cost of Retiring Encryption Keys on Time](13-key-retirement/main.pdf) · [Prior comparisons](13-key-retirement/PRIOR-REVISION.md) · [Local measurements](13-key-retirement/local_trial.csv)

**Lead with the purchase decision.** Theorem 11 prices two ways to guarantee a one-time migration under a common outage budget. A fixed calendar must cover every possible local deficit. Movable credits need only cover deficits that can occur together. In the modeled 1,792-record case, one lost date requires 608 fixed positions or 224 credits available on demand. The movable unit could cost up to $19/7$ times the fixed price before overheads erase the saving.

### Addendum A · When buying both services beats either alone

Under the same one-loss assumptions, allow a mix of fixed positions and $p$ movable credits. For the paper's specific inventory, the exact minimum fixed purchase is

$$
F(p)=\sum_{a\in\{128,160,224,96\}}\max(0,a-p).
$$

**Lower bound.** Each of the four disjoint two-date windows could suffer the outage. The local jobs then need the indicated $a$ extra positions. The entire pool can cover at most $p$ in that window. The four fixed purchases must be made before the loss is known.

**Achievability.** Put each fixed amount on its pair's second date. Make the pool available on that date if either day of the pair lost ordinary service. Only one pair can qualify. This covers its local jobs. Every unaffected pair can leave its spare ordinary capacity on its second date. The 64 records eligible on dates 2–5 fit on either day 2 or day 4. The 96 records eligible on dates 4–8 fit on either day 4 or day 8. Choose days 2 and 8 whenever their pairs survive, using day 4 for at most one displaced group. This proves feasibility on every calendar. Earliest-deadline service on the resulting positions realizes it without advance notice, by the exchange argument in Lemma 10.

At an illustrative movable price of 2.5 fixed units, the slope of $F(p)+2.5p$ changes sign at **128 movable credits**. Buy another 128 fixed positions. The total price is **448** versus 560 for all movable or 608 for all fixed. A procurement comparison limited to the two extremes misses this option.

**Main objection.** The flexible service must still work on the day ordinary service fails, with sufficient delivery rate. A shared authorization dependency could invalidate the comparison. The 40,960 local migrations measure synthetic envelope replacement and restoration. They give no evidence of a cloud provider's standby capacity.

**Decisive test.** Implement both policies against the same isolated archive of synthetic objects using a supported key service. Freeze the inventory and replay the clear calendar and each of the eight possible single-date outages. Verify replacement from a fresh process through the approved destination path. Report outstanding old-version dependencies, missed deadlines, confirmed restores, standby activation times and peak daily demand. Repeat with delayed standby and a shared service interruption. Report each failed restore even if its migration committed. Keep the theorem's original prices separate from the results under changed contracts.

**Venue route.** A storage implementation and these measurements would justify considering USENIX FAST. Its [2026](https://www.usenix.org/conference/fast26/call-for-papers) and [2027](https://www.usenix.org/conference/fast27/call-for-papers) calls include reliability and storage management or archival systems. These calls establish subject fit only.

## 2. Paper 12 · Fundamental linear algebra

[How Much Failure Telemetry Does a Quorum Need?](12-quorum-risk/main.pdf) · [Prior comparisons](12-quorum-risk/PRIOR-REVISION.md) · [Original rank checks](12-quorum-risk/observability.py)

**Lead with the exact dimension.** Given every proper joint margin and the total histogram, Paper 12 needs 19 extra linear counters to recover 67 majority placements. The number is incremental. A monitor built for a single comparison should also price one direct contrast counter.

**Main objection.** A generic row-space criterion already exists. The case for a mathematical paper turns on determining the dimension analytically for broad classes of queries and establishing when reconstruction is numerically stable.

### Addendum B · What if every threshold must be answerable?

Take $d$ pools with positive sizes $n_i$, total $N$, and a nonempty set $S$ of panel sizes from $d$ through $N$. Keep the paper's aligned histograms and independent uniform selection within pools, conditional on an allocation. For **each** size in $S$ require every allocation and every threshold from one to that size. These are hypothetical availability queries. No operational authority changes.

Let $m_t$ count all-positive allocations of size $t$ within the pool limits. For $d\le t\le\max S$ let $s(t)$ be the smallest requested size at least $t$. The proposed minimum number of additional exact linear counters, uniformly over all joint laws, is

$$
\sum_{t=d}^{\max S}\left(\min\{m_t,m_{s(t)}\}-1\right).
$$

**Proof.** All tail probabilities of the number of unavailable panel members determine its binomial moments and conversely. For an allocation $\rho$ of size $s$, the order-$t$ moment has coefficients

$$
A_{\rho j}=\prod_i\frac{\binom{\rho_i}{j_i}}{\binom{n_i}{j_i}},
\qquad |j|=t,
$$

in the basis $\prod_i\binom{x_i}{j_i}$ of Paper 12, where $x_i$ counts unavailable members. Proper margins remove all indices with a zero coordinate. Rows with a zero allocation also vanish. Higher panel sizes add no rows at this degree beyond $s(t)$. Indeed, subsample $s(t)$ members uniformly from a larger panel. Conditional on their allocation the subpanel is uniform, and its order-$t$ moment is the original moment times $\binom{s(t)}t/\binom{s}t$.

For $s=s(t)$, scale rows and columns by nonzero factors using $\binom{a}{b}=(a/b)\binom{a-1}{b-1}$. The resulting entries are $\prod_i\binom{\rho_i-1}{j_i-1}$. These count inclusions of labeled subsets of size $t-d$ in subsets of size $s-d$ on pools reduced by one each. The [classical inclusion-matrix theorem of Gottlieb](https://www.math.purdue.edu/~gottlieb/Bibliography/Incidence.pdf) gives full rank before restricting to functions constant on within-pool permutation orbits. An injection remains injective on restriction. For a surjection, average a preimage of an invariant vector over the permutations. The map commutes with that action, so the restriction remains surjective. The restricted rank is therefore $\min(m_t,m_s)$.

Mixing allocations as for a uniform panel on all $N$ sites recovers the pooled order-$t$ moment up to a nonzero factor. Thus the known total histogram supplies one direction per surviving degree. Distinct degrees have disjoint basis support. Summing and applying the observation-rank lemma proves the formula.

For three pools of eight and $S=\{3,5,7\}$ the contributions are $0,2,5,9,14$. **All thresholds require 30 extra counters**, eleven more than the majority-only workload. The check uses exact integer elimination on actual panel tail counts after removing margins by inclusion-exclusion. It also tests 53 small designs.

**Decisive test and venue.** Establish bounds on noise amplification for counters chosen at this minimum rank. Compare with direct counters at equal storage in bits and matched precision. Test both balanced and highly unequal pool sizes. A general conditioning result would support a case for the SIAM Journal on Matrix Analysis and Applications under its [scope](https://www.siam.org/publications/siam-journals/siam-journal-on-matrix-analysis-and-applications/) and [editorial policy](https://epubs.siam.org/journal/simax/editorial-policy). The inclusion theorem itself is established mathematics.

## 3. Papers 10–11 · Mathematical flagship

[Adaptive Checkpointing Under Write Budgets](10-11-checkpoint-recovery/main.pdf) · [Prior comparisons](10-11-checkpoint-recovery/PRIOR-REVISION.md) · [Proof and implementation audit](10-11-checkpoint-recovery/AUDIT.md)

**Lead with the finite comparison and the contact law.** Under a cap on every started write and two interruptions, the excess limiting reserve approaches zero with exponent $(5+\sqrt5)/2$. The integer solver handles individual admissions. The critical curve alone cannot identify the first quota attaining the unrestricted optimum.

### Addendum C · The first exact quota for one interruption

Assume the fixed layout menu and integer costs of Theorem 14. Every layout is available after each save. The difference between largest and smallest restore times is at most the smallest save cost. Write $r_i$ for the initial restore time and $L_w=\min_j(wc_j+r_j)$. For an integer slack $s>r_i$, define

$$
m=\#\{w\ge2:L_w<s\},\qquad
C(s)=s-r_i+\sum_{w=2}^{m+1}(s-L_w).
$$

Set $C(r_i)=0$. This is the unrestricted capacity from the paper's layout theorem. Since each active term increases by exactly one on the last integer step, $C(s)-C(s-1)=m+1$. Hence the workloads first feasible at slack $s$ are precisely $n=C(s)-g$ for $0\le g\le m$.

Removing $k$ attempts forfeits the last $k$ gains,

$$
D_k=\sum_{w=m+2-k}^{m+1}(s-L_w),\qquad
b_*(n)=m-\max\{0\le k\le m:D_k\le g\}.
$$

Here $D_0=0$. This is the first cap matching the unrestricted reserve because the gains decrease and every shorter target is feasible by truncation. Among the $m+1$ workloads in the band the exact fraction saving at least $k$ attempts is $\max(0,1-D_k/(m+1))$.

For one layout with $c=2$, $r=0$, $s=143$, there are 70 positive gains and the last gains in reverse order are $1,3,5,\ldots$. Thus $D_k=k^2$. The band runs from 4,973 to 5,043. At 5,000 useful slots the gap is 43, so the first cap is **64 attempts**. At 5,043 it is 70 despite identical minimum slack.

**Limiting shape.** Fix the menu and put $c_*=\min_j c_j$. Eventually $L_w=c_*w+r_*$, where $r_*$ is the least restart cost among the cheapest writes. For large $s$ and $k=O(\sqrt m)$ the final gains give $D_k=ke+c_*k(k-1)/2$ with $1\le e=s-L_{m+1}\le c_*$. For $0\le x\le1$, choose $k=\lceil x\sqrt{2m/c_*}\rceil$. The fraction saving at least $k$ tends to $1-x^2$. Since $C(s)\sim c_*m^2/2$, this resolves an order-$n^{1/4}$ scale for exact ties in this one-interruption model. The fractions weight integer workloads equally within one band. They predict no production workload distribution.

**Decisive test and venue.** Have an independent analyst verify the discrete comparison near saturation for two interruptions, including integer rounding on both sides. A general exact tie law for two interruptions remains open here. Submit the integrated analysis as a single manuscript for scheduling review once the proof and adaptive baselines have been checked. The [Journal of Scheduling](https://link.springer.com/journal/10951) explicitly covers theoretical advances and applied approaches in its [aims and scope](https://link.springer.com/journal/10951/aims-and-scope).

## Reproduce the addenda

From this directory, run `python3 -B verify-flagship.py` using Python 3.11 or later with assertions enabled. The script checks all 225 relevant pool sizes on nine calendars, then verifies ranks and first quotas. For the latter it independently minimizes over all first segment lengths and destinations for 14,544 job and menu combinations, then checks the paper's 1,000-slot example. Its unrestricted minimum of 272 extra slots first occurs at seven attempts. The paper's six-attempt optimum is 273.

Before any submission, compare the exact manuscript version against the venue's current rules on prior releases, overlap and AI assistance. No submission or acceptance is implied.
