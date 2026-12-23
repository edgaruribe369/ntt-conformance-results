# Which quantum communication commitments can an operator keep?

Edgar Uribe · Research note and reproducible pilot · 23 December 2026

[Related paper on demand and replenishment](../demand-uncertainty/) · [Tested preview results](fixed_capacity.json)

These priorities reflect prospective benefit, available data and testability. A service is critical only when an operator can identify a concrete dependency and consequence. None of the examples establishes a defect, incident or actual service failure.

| Rank | Research question | Potential and evidence |
| --- | --- | --- |
| 1 | How far ahead must a planner see to serve a fixed mix of mandatory and flexible requests? | Very high. Exact offline result, two public railway rate series, assumed requests and eligibility. |
| 2 | How much reserve must remain usable at the far end during a planned relay transition? | Very high for networks carrying continuity-sensitive applications. Requires independent operator data. |
| 3 | When can two mobile operators retire an old interconnect profile while retaining service? | Very high where partner changes must align. Public laboratory precedent, no production partner telemetry. |

## 1. Which requests can be assigned in advance?

[NEC and IBM Japan](https://www.nec.com/en/press/202611/global_20261117_01.html) reported an interoperability demonstration in November 2026 using both a quantum key distribution (QKD) contribution and post-quantum cryptography (PQC). Peer authentication was separate. The demonstration does not establish that a service requiring both can omit either. [ITU-T Y.3833](https://www.itu.int/ITU-T/recommendations/rec.aspx?lang=en&rec=16626) supplies an operational rationale for studying continuity.

Consider two **preauthorized service classes**. Some requests require the primary service. Others are already eligible for a separately provisioned service. A planner never changes an application's eligibility or the cryptographic properties required by either class. If every request requires the primary service, set all eligibility limits to zero. This study only allocates fungible work counts. It does not define a cryptographic protocol.

### Model

Slots end at increasing integer seconds $t_1,\ldots,t_n$. Each slot has usable primary supply $s_i$, demand $d_i$ and an upper bound $u_i$ on eligible demand that can be served independently, with $0\le u_i\le d_i$. Counts are nonnegative integers in a common unit. Charge one unit per unit assigned independently. No expiry, inter-slot quotas, switching costs, sharing restrictions or additional capacity limits are assumed.

An initially full primary store holds at most $B$. The planner knows the current slot before assigning it. It chooses $0\le x_i\le u_i$ and ends at

$$I_i=\min(B,I_{i-1}+s_i-d_i+x_i),\qquad I_0=B.$$

Negative inventory means infeasibility. Supply and demand net within a slot. The objective is to minimize $\sum_i x_i$ while completing every request.

### Result 1. Capacity and minimum independent volume

Set $R_n=0$. Working backward, define

$$R_{i-1}=\max(0,R_i+d_i-u_i-s_i).$$

A feasible plan exists exactly when $\max_i R_i\le B$. In that case the following forward rule is optimal.

$$x_i=\max(0,R_i-I_{i-1}-s_i+d_i).$$

**Proof.** Any successful decision must leave $R_i$ or more. Even assigning all eligible work elsewhere therefore requires at least $R_{i-1}$ on entry. This backward induction gives necessity. For the proposed rule, $I_{i-1}\ge R_{i-1}$ implies $x_i\le u_i$. The target is at most capacity. The ending stock is the larger of $R_i$ and the capacity-clipped stock from using the primary service alone. This gives sufficiency by induction.

Compare against any feasible rival. Its ending stock is at least the target and at least its own primary-only ending stock. Induction gives at least the proposed plan's stock at every step. When the proposed plan uses the alternative, it fills only to the target and spills nothing. In every other slot, the rival's greater or equal opening inventory and nonnegative assignment imply at least as much spill. By conservation, the rival's total alternative volume equals final inventory plus total spill plus a constant common to both plans. It cannot be lower. Both scans take linear time. ∎

**Additional check.** The computed volume also equals the cumulative shortage from using the primary service until exhausted, ignoring eligibility in that comparison alone. Let $F_i$ be the inventory after that diagnostic rule and $g_i$ its cumulative shortage. Define $L_i=(R_i-F_i)_+$. Inductively $I_i=F_i+L_i$ and the proposed cumulative alternative volume is $g_i+L_i$. For the inductive step let $z=F_{i-1}+s_i-d_i$. If $L_{i-1}>0$, then $z+L_{i-1}=R_i-u_i\le R_i$. If $L_{i-1}=0$, the preliminary stock is simply $z$. In either case the ending stock is $\max(R_i,\min(B,z))$, and $L_{i-1}+x_i=(-z)_++L_i$. Initially both excesses vanish, and $R_n=0$ gives $L_n=0$. This comparison is an identity for the objective only. The diagnostic rule can violate eligibility.

### Result 2. The exact preview required by this rule

A planner with a perfect preview of $h$ seconds recomputes the target at $i$ using only future slots ending through $t_i+h$, with zero terminal requirement. It applies the same minimum assignment rule. A request that cannot be served within its eligibility limit counts as a planning failure. The result below is specific to this rule and a fixed input trace.

Write $Z_i=\sum_{j\le i}(d_j-u_j-s_j)$, and let $e(i)$ be the earliest index maximizing $Z_j$ over $i\le j\le n$. For feasible full information, the minimum preview is

$$h_* = \max_{i:x_i>0}\left(t_{e(i)}-t_i\right),$$

using the full-information assignment and the convention that an empty maximum is zero.

**Proof.** Unrolling the backward recurrence gives $R_i=Z_{e(i)}-Z_i$. Truncating the maximum can only lower the target. Until the first departure from the full-information plan, the two planners have identical opening stock. A lower target cannot change a zero assignment. Where the full-information assignment is positive, any strict target reduction leaves less than $R_i$, making eventual completion impossible by Result 1. Equality of the targets at every positive assignment is therefore necessary. It is also sufficient by induction. The first time the running maximum equals the complete maximum is $t_{e(i)}$, yielding the formula. A backward scan maintains the earliest attaining index by replacing it on ties. The total time is linear. ∎

A controller could always choose to reserve more proactively. This theorem concerns the specified minimum-assignment rule. Perfect preview is an information benchmark. It is no promise about forecasting accuracy.

### Field-derived pilot

The [Czech railway testbed paper](https://doi.org/10.1007/s11128-026-05215-z) and [Jiří Weiss dataset](https://doi.org/10.5281/zenodo.15873852) provide 16,555 COW and 11,050 T12 normalized rate observations. They supply no aligned request stream here. The following comparisons therefore **cannot validate a real application's demand multiplier**. The CC BY 4.0 source is transformed into interval totals using either the earlier or the later reading for every gap. Multiplying by elapsed seconds gives normalized rate-seconds. The programs scale by one billion to use integers.

Fix a modeled demand rate of 0.95. Let 10% of each slot's demand be independently eligible. Let $B$ be the integer midpoint of the minimum capacities with and without eligibility, rounded down. The two hold conventions recompute those capacities separately.

| Rate series | Rate held | Mandatory minimum | All-primary minimum | Tested capacity | Minimum preview | Independent volume |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| COW | Earlier | 759.03 | 1,064.67 | 911.85 | 1,130 s | 152.82 |
| COW | Later | 854.88 | 1,161.62 | 1,008.25 | 1,440 s | 153.37 |
| T12 | Earlier | 33.53 | 207.48 | 120.51 | 150 s | 90.00 |
| T12 | Later | 35.17 | 176.55 | 105.86 | 310 s | 124.39 |

The [fixed-capacity check](fixed_capacity.json) holds each trace and storage limit constant as eligibility varies. The selected capacity is the midpoint computed at 1% eligibility. Its value is displayed rounded to two decimals. Each horizon is the shortest sufficient perfect preview in seconds.

| Series | Rate held | Fixed capacity | 1% eligible | 5% eligible | 10% eligible |
| --- | --- | ---: | ---: | ---: | ---: |
| COW | Earlier | 1,048.80 | 1,290 | 210 | 0 |
| COW | Later | 1,145.52 | 1,650 | 0 | 0 |
| T12 | Earlier | 152.21 | 3,390 | 310 | 150 |
| T12 | Later | 135.57 | 3,380 | 310 | 0 |

In the earlier-rate T12 scenario the planning horizon falls from 3,390 to 150 seconds as the eligible fraction increases. All three schedules assign the **same total volume** of 55.276 normalized rate-seconds independently. The additional flexibility changes when work is assigned. The later-rate sensitivity case uses a different fixed capacity and reaches zero at 10% eligibility. At 10% eligibility in the earlier-rate scenario, T12 instead requires 470 seconds at its smallest feasible capacity, and zero seconds at the all-primary capacity. The corresponding COW values are 2,970 and zero.

[Volume replay](continuity.json) covers 72 scenarios, combining two series, two rate conventions, three demand rates, three eligibility fractions and two eligibility calendars. The intermittent calendar uses the assigned fraction when an interval starts in the first 1,800 seconds of an hour measured from the series origin, and zero otherwise. The [preview replay](lookahead.json) covers 36 scenarios using the constant eligibility calendar and three capacity positions. These cases model possible customer behavior. The railway files contain supply rates alone.

### Evidence against overclaiming

[Rejo et al.](https://arxiv.org/abs/2610.27332) study joint buffer filling and routing in a hybrid QKD/PQC architecture. [Ofoe, Wang and Wu](https://arxiv.org/abs/2511.12029) already analyze the minimum horizon needed to match a storage controller's full-information decisions. [Prat et al.](https://arxiv.org/abs/2411.17463) study finite-horizon approximation in energy storage. These results rule out treating buffer allocation or the concept of minimum preview as new. The specific candidate for comparison is the linear-time earliest-maximum formula under per-slot eligibility limits. It may also follow from established storage and flow methods. Priority has not been established.

**Verification.** Direct enumeration checks 24,700 small volume cases. Separate tests check 23,328 small preview cases, compare the scan with binary search over simulated horizons, and verify its boundary on both traces. A seeded oracle explores reachable inventories for 3,000 further cases, with 93,818 preview comparisons against a direct future scan. A mismatched optimum or threshold rejects the implementation. Before operational use, collect synchronized request and eligible-volume counters, delivery latency, usable supply, spill, expiration and policy state. Hold back a second period and test predictions with actual forecast errors.

### Reproduce

Use Python 3.12 and its standard library. Download the original data_COW.txt and data_T12.txt files from [Zenodo](https://doi.org/10.5281/zenodo.15873852) into a folder called inputs. Each source digest is checked. No raw rate files or key material are bundled.

```sh
python3 -B continuity.py inputs | cmp - continuity.json
python3 -B lookahead.py inputs | cmp - lookahead.json
python3 -B fixed_capacity.py inputs | cmp - fixed_capacity.json
python3 -B test_industry.py
```

## 2. How much reserve survives a planned relay transition?

[Toshiba's March 2026 bridging announcement](https://www.toshiba.eu/newsroom/quantum-safe-networks/) describes connecting geographically separated networks. [ITU-T Y.3830](https://www.itu.int/rec/T-REC-Y.3830/en) addresses protection and recovery of key supply. [The Cambridge network study](https://doi.org/10.1038/s41534-019-0221-4) demonstrates key delivery over a changing route. A useful next question concerns multiple customer groups sharing the same reserve while one approved route is temporarily unavailable for maintenance.

**Proposed test.** Freeze an operator-approved set of paths and a maintenance calendar. In an offline, time-expanded flow model, require endpoint delivery by the contracted deadline. Enforce shared inventory and relay costs exactly once per use. Compare a schedule fixed before the maintenance notice with one permitted to change after notice. Publish the minimum advance notice and the difference in required storage, together with a verifiable schedule or an infeasibility bound. Include a control where the routes share no delivery resources.

**Evidence gap.** The [Cambridge data](https://doi.org/10.17863/CAM.44524) can check observed store totals. They alone cannot identify per-customer requests or shared capacity. A trace with simultaneous arrivals, dispatch counts and planned route changes is essential. Reject the proposed gain if the best static schedule matches the adaptive one across held-out calendars.

## 3. When can a mobile operator retire a legacy interconnection profile?

[Ericsson and Telefónica Germany](https://www.ericsson.com/en/press-releases/3/2026/ericsson-and-telefonica-germany-achieve-interoperable-quantum-safe-5g-roaming) reported a laboratory demonstration on 21 December 2026 involving hybrid TLS key establishment for 5G roaming. [GSMA PQ.05](https://www.gsma.com/solutions-and-impact/technologies/security/wp-content/uploads/2019/03/PQ.05-Post-Quantum-Cryptography-for-5G-Roaming-use-case-1.pdf) already addresses the roaming use case. A specific operational question is when both endpoints can support all required service classes after retirement, including during planned certificate and software rotations.

**Proposed test.** Use consenting operators' anonymized, offline change calendars, compatibility declarations, test matrix outcomes and per-partner service volumes. Compute the earliest calendar position at which every mandatory partner pair has an approved configuration at both ends for the entire maintenance window. Model authentication and key establishment separately. Treat unknown compatibility as unresolved. Compare with the simpler date inferred from each operator's first successful laboratory trial.

**Evidence gap.** Successful combinations cannot establish population-wide readiness without an inventory of required partners and modes. The proposed method must forecast held-out interoperability test outcomes better than the simple first-success rule or provide an independently valuable bound on unresolved coverage. No roaming traffic or endpoints were tested here.

## Scope and attribution

These priorities reflect the author’s assessment of potential research value. Only the first has been implemented in this note. No product flaw, uncompensated key shortage, deployment guarantee, or cryptographic security claim is inferred. Derived calculations on published field measurements credit Jiří Weiss under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is available under the accompanying MIT license.
