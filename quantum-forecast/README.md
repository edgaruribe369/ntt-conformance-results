# How forecast precision changes the required key reserve

[Read the paper](Quantum-Forecast.pdf) · [LaTeX and references](paper/main.tex) · [Single-target margins](SINGLE.md) · [Citation catalog](../papers/)

Edgar Uribe · 23 December 2026

For a key service with preauthorized classes, the planner may know roughly how much stock a future interval requires. How precisely must it represent the reserve target? At one fixed horizon the answer is a backward scan. Across every horizon and storage capacity it is a collection of thresholds. For the particular minimum-assignment policy below, **a single downward error of one unit at an unknown positive target can erase the entire worst-case storage benefit of perfect preview**. Exact zeros matter in the opposite direction. Preserving them can make an upward allowance cost-free on a given trace.

The operational question is availability subject to fixed eligibility. No cryptographic protocol is changed. A request requiring a specified service retains that requirement, even when the store is empty. The model studies aggregate service counts, never secrets. Its evidence is measured railway key rates with modeled requests, assignments and rounding. It establishes no vendor defect or quantitative claim about deployed equipment.

## Check all results

Run `bash verify.sh` in this directory for generated tests, or `bash verify.sh inputs` to include field data. The suite includes an independent integer dynamic program, a second field replay using rational parsing, and a direct check of the one-error margins. Compare [the two tolerance models](single_field.json) before using a single-slot result for a batch update. The manuscript includes the proofs and references. Build it with two passes of pdflatex on main.tex from the paper directory.

## Reproduce

Use Python 3.12 and the standard library. Download the original data_COW.txt and data_T12.txt from [Jiří Weiss on Zenodo](https://doi.org/10.5281/zenodo.15873852) into a directory named inputs, preserving line endings. The scripts validate SHA-256 digests. The first command requires no field data. All three commands run locally.

~~~sh
set -eo pipefail
python3 -B test_frontier.py | cmp - tests.json
python3 -B replay.py inputs | cmp - replay.json
python3 -B guards.py inputs | cmp - guards.json
~~~

- [frontier.py](frontier.py) computes the exact target test, complete capacity curve and inverse horizon queries.
- [replay.json](replay.json) records each breakpoint and the effect of four rounding grids.
- [guards.json](guards.json) reports the largest no-extra-volume target allowance.
- [tests.json](tests.json) summarizes direct comparisons. The separate corner checks are counted in guards.json.

## What the data show

A primary store begins full. Demand is modeled at 0.95 normalized units per second. In each interval, 1%, 5% or 10% of the demand is independently eligible. For each series and rate-hold convention the fixed capacity is the integer midpoint of the fully planned minima with 0% and 1% eligible. It stays unchanged across the three eligibility comparisons. Volumes and capacities in the tables are in normalized rate-seconds. A sensitive slot means that lowering only its exact target by the smallest integer unit defeats service at this capacity under the specified rule.

| Series | Rate held | Eligible | Fixed capacity | Full-preview minimum | Zero-preview minimum | Required perfect preview (s) | Sensitive slots |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| COW | Earlier | 1% | 1,048.80 | 1,032.94 | 1,063.15 | 1,290 | 5 |
| COW | Earlier | 5% | 1,048.80 | 910.08 | 1,051.16 | 210 | 1 |
| COW | Earlier | 10% | 1,048.80 | 759.03 | 1,041.18 | 0 | 0 |
| COW | Later | 1% | 1,145.52 | 1,129.42 | 1,159.63 | 1,650 | 5 |
| COW | Later | 5% | 1,145.52 | 1,005.93 | 1,142.73 | 0 | 0 |
| COW | Later | 10% | 1,145.52 | 854.88 | 1,128.48 | 0 | 0 |
| T12 | Earlier | 1% | 152.21 | 96.93 | 205.96 | 3,390 | 36 |
| T12 | Earlier | 5% | 152.21 | 48.73 | 199.88 | 310 | 4 |
| T12 | Earlier | 10% | 152.21 | 33.53 | 174.54 | 150 | 1 |
| T12 | Later | 1% | 135.57 | 94.58 | 175.13 | 3,380 | 34 |
| T12 | Later | 5% | 135.57 | 51.32 | 169.43 | 310 | 3 |
| T12 | Later | 10% | 135.57 | 35.17 | 124.36 | 0 | 0 |

Taking the earlier rate throughout each gap and taking the later rate provide two sensitivities. The [railway measurements](https://doi.org/10.1007/s11128-026-05215-z) span 24 January to 13 February 2023 with 16,555 COW and 11,050 T12 readings. Multiplying the normalized rate by gap duration turns the measurements into supply proxies. The time grid is irregular. The integer scale is one billionth of a normalized rate-second. This scale is computational. It cannot be interpreted as a physical key or as an actual hardware resolution.

Across the 12 profiles there are 157 capacity levels including initial levels. Each breakpoint and the preceding second, plus fixed control durations, yielded 372 distinct profile-duration comparisons. All matched the independent backward viability calculation. With T12 held earlier and 1% eligibility, only 36 of 11,049 slots are sensitive at the chosen capacity. This is a worst-case statement. It gives no frequency of relevant forecast errors.

### What to preserve when rounding

We rounded complete targets independently to multiples of 0.001, 0.01, 0.1 and 1 normalized rate-second. Floor rounding required the zero-preview capacity in all 48 comparisons. Ceiling rounding delivered all requests at the selected capacities without increasing total independent volume. These observations depend on the workloads.

The next experiment permits every target to rise independently by an amount in $[0,m]$. Under the first convention even a zero target can become positive. Under the second convention zeros stay exactly zero. The largest $m$ compatible with no additional independent volume was **zero** in every all-target scenario. Preserving zeros changed the threshold.

| Case | 1% eligibility | 5% | 10% |
| --- | ---: | ---: | ---: |
| COW earlier | 1.520 | 13.510 | 23.485 |
| COW later | 1.995 | 18.890 | 33.140 |
| T12 earlier | 1.520 | 7.600 | 23.061 |
| T12 later | 1.425 | 7.125 | 22.621 |

These figures are rounded for presentation. Use the integer table in guards.json for threshold comparisons. At $m=1$, allowing zero targets to rise cost one additional normalized rate-second of independent volume in nine cases and two in three cases. Preserving zeros kept the optimal total in all 12. A certified zero must be known to be zero. An estimate rounded down to zero carries no such guarantee.

## Model

At the end of slot $i$ the service knows the current supply $s_i$, demand $d_i$ and limit $0\le u_i\le d_i$ on independently eligible demand. Counts and times are integers. The store has capacity $B$ and $I_0=B$. Set $g_i=d_i-s_i$. Given nonnegative target $T_i$, the specified controller assigns

$$x_i=\min\{u_i,[\min(B,T_i)-I_{i-1}+g_i]_+\},\qquad
I_i=\min(B,I_{i-1}-g_i+x_i).$$

A negative inventory means failure. The controller need not reach a high requested target when eligibility is insufficient. Slots net arrivals and requests simultaneously. The model assumes no expiry, switch cost, intertemporal quotas or shared constraints on the independent service. Feasibility means serving every request on this finite record. The objective after feasibility is minimizing total independent volume $\sum_i x_i$.

## 1. Exact viability for arbitrary target sequences

Define $Q_n=0$ and work backward with

$$Q_{i-1}=[Q_i+g_i-u_i\mathbf{1}_{T_i\ge Q_i}]_+.$$

**Theorem.** A target sequence succeeds exactly when $B\ge\max_i Q_i$.

**Proof.** Any solution must hold at least $Q_i$ on exiting slot $i$ if the suffix requires that amount. This is impossible when $B<Q_i$. Otherwise put $y=I_{i-1}-g_i$. If $T_i\ge Q_i$, the policy reaches at least $Q_i$ precisely when $y+u_i\ge Q_i$. If $T_i<Q_i$, a state below $Q_i$ cannot be brought up to it, and a state already at or above it stays sufficient. The latter condition is $y\ge Q_i$. Restricting entering inventory to nonnegative counts gives exactly $Q_{i-1}$. Backward necessity and forward sufficiency follow by induction including the full initial store. ∎

Set $R_n=0$, $R_{i-1}=[R_i+g_i-u_i]_+$ and $B_0=\max_i R_i$. The same argument with access to any eligible assignment shows that $B_0$ is the least feasible capacity under unrestricted planning. The target $T_i=R_i$ attains it. For any $B\ge B_0$ call the resulting inventory and assignment the full plan.

**Minimum-volume claim.** The full plan has the least inventory at every date among successful assignments. Its post-slot inventory is $\max(R_i,\min(B,I_{i-1}-g_i))$. Every successful rival must preserve $R_i$ and cannot lower its own pre-assignment inventory except by clipping overflow. Induction gives the ordering. In slots with positive full-plan assignment the store cannot overflow since the target is at most $B$. In all other slots a rival's opening inventory and assignment are at least as large as the full plan's. Thus rival spill is at least as large slot by slot. By conservation its total independent volume equals final inventory plus cumulative spill plus a constant. This proves the claim. ∎

## 2. Computing every assignment threshold at once

Let $G_j=\sum_{i=1}^j g_i$, $G_0=0$. Define a diagnostic path $F_0=B$, $F_i=\min(B,[F_{i-1}-g_i]_+)$. It ignores the eligibility limit when covering a shortage.

**Lemma.** For every $B\ge B_0$ the full inventory is $I_i=\max(R_i,F_i)$.

**Proof.** At the origin $B\ge R_0$. If $F_{i-1}\ge R_{i-1}$ the claim follows directly by substitution. Otherwise $R_{i-1}>0$ and $R_{i-1}-g_i=R_i-u_i\le R_i$. Both the full pre-assignment balance and the diagnostic balance are at most $R_i$. The full plan therefore exits at $R_i$. ∎

For each $i$ put $E_i=G_i+R_i$. If $u_i=0$ or $E_i\le G_{i-1}$, put $K_i=0$. Otherwise let $j$ be the greatest index in $[0,i-1]$ with $G_j\ge E_i$, or $-1$ if none exists. Then put

$$K_i=E_i-\min_{j<k\le i-1}G_k.$$

**Theorem.** At every $B\ge B_0$ the full plan has $x_i>0$ exactly when $B<K_i$.

**Proof.** Positive assignment requires $u_i>0$ and $I_{i-1}<R_i+g_i=E_i-G_{i-1}$. Otherwise no assignment is needed or possible. For positive right-hand side and positive $u_i$, $R_{i-1}$ is strictly below that threshold. By the lemma the test reduces to $F_{i-1}<E_i-G_{i-1}$. Invert the complementary inequality backward. For positive $z$, $F_k\ge z$ requires $B\ge z$ and, when $k>0$, $F_{k-1}\ge z+g_k$. For $k=0$ only $B\ge z$ remains. The successive demands on capacity are $E_i-G_k$ until the first nonpositive requirement, at which point all earlier constraints vanish. The greatest of the positive requirements is precisely $K_i$. ∎

For each successive prefix retain indices of its suffix maxima and minima. In the maxima stack the values strictly decrease with index. Pop earlier values no larger than the newest, since a later equal or larger value dominates them in every last-crossing query. A binary search gives $j$. In the minima stack values strictly increase and a new smaller or equal value removes earlier larger or equal values. The first retained index after $j$ realizes the required minimum. Both stacks initially process prefix zero, and each index enters and exits at most once. Two binary searches per slot cost $O(n\log n)$ operations in total using $O(n)$ storage.

## 3. A threshold for every preview length

Suppose $0\le T_i\le R_i$. Then

$$B_{\min}(T)=\max(B_0,\max_{i:T_i<R_i}K_i).$$

**Proof.** Until the first departure from the full plan, opening stocks coincide. A lower target cannot change a zero assignment. At a positive assignment any strict target reduction reduces the assignment and leaves less than $R_i$, from which future service is impossible. Thus success requires and suffices that every full-plan positive assignment use the complete target. Apply the threshold theorem. Empty inner maxima are zero. ∎

Write $Z_j=\sum_{k=1}^j(g_k-u_k)$ and $e(i)$ for the earliest maximizer of $Z_j$ for $j\ge i$. Unrolling $R$ gives $R_i=Z_{e(i)}-Z_i$. A preview of $h$ seconds restricts this maximum to $t_j\le t_i+h$, with $t_i$ the end of slot $i$. The restricted target equals $R_i$ exactly when $h\ge\lambda_i=t_{e(i)}-t_i$. Thus

$$B_{\min}(h)=\max(B_0,\max_{\lambda_i>h}K_i),\qquad
h_{\min}(B)=\max_{K_i>B}\lambda_i\quad(B\ge B_0).$$

The earliest maximizers are obtained by a backward scan retaining earlier ties. Group equal delays, process in decreasing order and store a breakpoint only on a strict increase of the running maximum. This gives the complete curve in $O(n\log n)$ operations. For just one horizon, a sliding maximum and Section 1 suffice in linear time.

## 4. An exact one-error statement and an upper guard

For the class of complete target histories with at most one positive target decreased by one unit, the robust capacity is exactly $B_{\min}(0)$. Indeed the worst requirement over all possible affected indices is $\max(B_0,\max_{R_i>0}K_i)$. Since timestamps strictly increase, $R_i>0$ is equivalent to $\lambda_i>0$. This proves the claim directly. It concerns a fixed minimum-assignment controller. Another controller can proactively assign more independent volume or preserve a guard.

For arbitrary coordinatewise bounds $L\le T\le U$, the lower corner determines robust feasibility when all values in the box are allowed. Conditional on that feasibility, the upper corner determines maximum independent volume. To prove both statements write the raw post-assignment balance as $\max(y,\min(y+u_i,\min(B,T_i)))$. It is nondecreasing in both $y$ and $T_i$. Inventory and overflow are therefore nondecreasing by induction. Conservation gives monotone total volume. A lower-dimensional uncertainty set may exclude the corners, in which case these tests are sufficient bounds.

When $L=R$ and $U_i=R_i+m$ for selected slots only, the upper test detects exactly when the total remains minimal over the entire box. Because of target clipping, all $m\ge B$ act identically on the selected slots. If $m=B$ preserves volume the allowance is unbounded. Otherwise binary search on $[0,B]$ finds the largest free integer increment in $O(n\log(2+B))$ operations. This bound on additional target error presumes perfect classification of the selected slots.

## 5. Tests and limits

Direct enumeration covers 6,175 streams through three slots with supplies and demands in 0 through 2 and every eligible integer quota. It compares 160,435 arbitrary target vectors, 25,477 full-plan active sets and 35,983 horizon choices. It checks every possible single downward error by simulating capacities in increasing order. A further 1,000 seeded streams extend the horizon through ten slots. Separate tests exercise 41,346 upper-box configurations, including increments beyond capacity and a case where an unclipped target would discard independent work.

A deployment study should predeclare rounding, eligibility, inventory semantics, target production and reporting precision. Record attempted and served aggregate counts, losses, spill, quota use and delivery times, keeping key contents out of telemetry. Evaluate on previously unused periods. Unknown future rates, common infrastructure limits, simultaneous retries, expiry and per-service quality constraints can invalidate exact predictions. The minimum horizon assumes perfect information through the chosen time. It is a historical benchmark.

## Prior work and sources

The [earlier planning pilot](https://github.com/edgaruribe369/ntt-conformance-results/tree/540c4e7d0f90baac2caa78f47abba375a672e1f1/quantum-continuity) already reports the one-capacity horizon, rate conventions and fixed-capacity comparison. This extension adds all-capacity inversion, target precision and upper-corner cost tests. The following work bounds the scope of any novelty claim.

- [Kruk, Lehoczky, Ramanan and Shreve](https://arxiv.org/abs/0710.2977) give an explicit formula for two-sided reflection. A clipped stock recursion is classical.
- [Gijsbrechts et al.](https://doi.org/10.1111/poms.14069) study robust inventory management with volume flexibility, premium sourcing and a lookahead policy for backlogged demand. A fixed service deadline and a preauthorized alternative ceiling give different constraints here.
- [Prat et al.](https://arxiv.org/abs/2411.17463) and [Ofoe, Wang and Wu](https://arxiv.org/abs/2511.12029) study when limited forecasts reproduce storage schedules. The application here minimizes independent work under a hard service constraint and returns a complete discrete capacity curve.
- [Rejo et al.](https://arxiv.org/abs/2610.27332) and [Lauterbach, Mehic and Voznak](https://doi.org/10.1016/j.osn.2026.100878) study network allocation and buffer-aware relay service. This single-store model assumes fixed service eligibility.
- [ITU-T Y.3823](https://www.itu.int/rec/T-REC-Y.3823/en) concerns end-to-end quality allocation. [Y.3833](https://www.itu.int/rec/T-REC-Y.3833/en) concerns dependability. The [ITU-T report on hybrid key management](https://www.itu.int/dms_pub/itu-t/opb/tut/T-TUT-ICTS-2026-5-PDF-E.pdf) discusses operational differences between cryptographic approaches. None endorses this controller.

This is a targeted prior-art comparison. Equivalent algorithms under different terminology remain possible. The mathematical claim is the explicit consequence of this rule and these assumptions. The [Jiří Weiss rate measurements](https://doi.org/10.5281/zenodo.15873852) are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Derived results integrate rate samples and add modeled load, reporting and rounding scenarios. The accompanying [MIT license](LICENSE) applies to original software.
