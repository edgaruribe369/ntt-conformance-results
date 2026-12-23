# Three follow-up studies in quantum link operations

Edgar Uribe · 23 December 2026 · Research proposals and pilot results

## 1. How much does unknown request timing change the reserve?

**Best next study.** A planner may know how much material a group uses in each reporting period and the largest permitted request rate. The timing of individual requests may be unavailable. Can an operator certify the minimum reserve for all request patterns consistent with that information, without transferring a request log?

The [ITU-T Y.3827 measurement methodology](https://www.itu.int/rec/T-REC-Y.3827-202504-I/en) distinguishes request and supply measurements. [ETSI GS QKD 015](https://www.etsi.org/deliver/etsi_gs/QKD/001_099/015/01.01.01_60/gs_qkd015v010101p.pdf) covers link consumption and reservations. Neither establishes that a specific operator enforces the following idealized slot cap.

### Model and proof

Consider nonnegative integer supplies in a block of n slots. Total demand D is fixed, and demand in any slot is an integer from 0 to c. Assume D ≤ nc, independent choices across blocks, an initially full finite store, and simultaneous netting as in the reserve study. No expiry is modeled.

For every interval of length l the greatest possible demand inside it is min(D,cl). To attain it, place that much inside, then distribute the remainder outside. This is possible because D ≤ nc. Subtract the interval's supply to obtain its worst deficit. Maximizing this expression over prefixes, suffixes and all internal intervals gives the three worst partial sums. Net deficit over the full block is fixed. These four numbers compose across independent blocks because the only variable parts of an interval crossing blocks are its first suffix and last prefix, which can be chosen independently.

When c is positive, write D = qc + r with 0 ≤ r < c. For lengths at most q, compute a bounded-length maximum segment of c minus supply using a sliding minimum of prefix sums. If r is positive also check length q + 1. Every longer interval can be shortened while preserving maximum demand and only decreasing supply. This gives linear time for ordered blocks. If D is zero the three maxima are zero. For unknown supply order, place the l smallest supplies into the candidate interval. The same maximum applies to prefixes, suffixes and internal segments. The reference program sorts and accumulates positive differences between the first q supplies and c, with one possible extra term for r.

When D = nd and nominal demand is d per slot, put δ = max over integer l in [0,n] of min(D,cl) − dl for each block. Compared with nominal demand at unchanged supply resolution, the additional reserve cannot exceed the sum of the two largest δ values, padded with zeros. A maximizing interval changes demand only in its two partial blocks. Each increase is at most that block's δ. The bound is attainable with constant supply d in each block, concentrating demand into a suffix and a later prefix. This is a worst-case bound and supplies no probability of depletion.

### Pilot and rejection rule

Use the [Horgan et al. baseline CSV](https://zenodo.org/records/21792844/files/characterisation_perturbation_baseline.csv?download=1), all 315 readings. Each record supplies the integer part of the reported rate divided by 256 in one hypothetical second. For each attenuator setting, nominal demand is the integer part of 95% of the mean supply. Each block has 15 rows. Only the rates and settings were measured. The timing and demand are modeled.

| Attenuation | Constant demand, ordered supply | Same block totals, 110% peak, ordered supply | Same totals and peak, unordered supply |
|---|---:|---:|---:|
| 9 dB | 4,253 | 8,334 | 12,037 |
| 12 dB | 1,204 | 5,782 | 5,904 |
| 15 dB | 391 | 2,551 | 3,229 |

The 15 dB case uses 1,290 nominal units per slot and a 1,419 peak. Under the model, uncertainty in demand timing costs more than discarding supply order at constant demand. Each instance uses the same total demand as the constant baseline. No conclusion about the likelihood of these demand schedules follows.

The tests exhaust 6,080 single-block and 8,100 paired comparisons against enumeration. Any disagreement rejects the formula under the tested assumptions. For an operational study, freeze budgets, units and slot boundaries before replaying consenting operators' aligned production and demand counts on later periods. Check whether the demand constraints actually hold. A shortage with compliant inputs and a full starting reserve at the calculated limit would contradict the model or its implementation. Unobserved demand cannot be inferred from fulfilled requests.

Prior work includes [network calculus](https://infoscience.epfl.ch/record/282/files/netCalBook.pdf), [length-constrained segment algorithms](https://doi.org/10.1145/1328408.1328414) and [probabilistic modeling of key depletion](https://doi.org/10.1088/1402-4896/ae4f3a). The contribution to evaluate is exact joint reporting of bounded demand and partially ordered supply. Those separate mathematical techniques predate this proposal.

### Check with irregular field intervals

The [Czech railway testbed](https://doi.org/10.1007/s11128-026-05215-z) and [normalized data](https://doi.org/10.5281/zenodo.15873852) allow a second experiment with different intervals. Use the elapsed seconds to scale each slot's maximum request. For an interval with cumulative ceiling C and total block demand D, the exact maximum request is min(C,D). A moving boundary splits saturated intervals from those that can use their full ceiling. A monotone deque gives the best unsaturated start. See Sections 21–22 of the [paper](../Quantum-Reserve.pdf) for the proof and [irregular.py](irregular.py) for the implementation.

On 64-interval blocks with nominal demand 0.95, changing the peak from 100% to 110% of nominal increases the modeled T12 reserve from 207.5 to 1,903.2 normalized rate-seconds using the earlier reading in each interval. Using the later reading gives 176.6 to 1,868.3. At nominal demand 1.00, the earlier-rate ratio falls to 1.13. The [entire sensitivity grid](irregular.json) is available. The time series measure normalized rates. The peak constraint, interpolation convention and demand are assumptions. A direct enumeration checked 7,465 small variable-ceiling cases.

## 2. What can be guaranteed between inventory readings?

The [Cambridge network study](https://www.nature.com/articles/s41534-019-0221-4) describes the replenishment of global key stores. The [Cambridge public dataset](https://doi.org/10.17863/CAM.44524), file 3b_1.txt, gives 73,394 inventory readings spanning 86,400 seconds. The observed maximum peak-to-later-trough decline is 201 global keys. Exactly 13,007 integer-second positions between readings lack a recorded value. This does not establish a fault, missed transfer or shortage.

For an isolated missing tick between a and b under assumed maximum rise U, decline d and capacity C, the feasible range is [max(0,a−d,b−U), min(C,a+U,b+d)]. Every integer in it satisfies both transitions. Distinct missing ticks are separated by known readings, so choices are independent. The largest possible decline follows by scanning each lower endpoint against the greatest earlier upper endpoint, updating that upper record only afterward. The minimum is the observed decline since monotone interpolation between measured endpoints preserves the drop and is feasible.

At C = U = 1,000 and d = 1, the sharp range is [201,202]. At d = 10 it is [201,211]. At d = 1,000 it is [201,1,000]. Rate limits and the one-second grid are scenarios. No inventory below an observed minimum is asserted. The test enumerated 3,838 small cases. A stronger follow-up should handle arbitrary gaps and jointly optimize timestamp retention under uncertainty. Sampling bias in drawdown is already known in [stochastic models](https://www.cs.rpi.edu/~magdon/ps/tech/mdd_tech.pdf).

## 3. Can one reporting schedule support several operating policies?

For nominal loads 90%, 95% and 99%, reuse one choice of detailed blocks while allowing a distinct reserve limit per profile. Maintain a vector of worst suffixes, update each coordinate for the same reporting decision, and discard any candidate violating a profile. Two partial plans with identical vectors admit identical continuations. Keep the cheapest and break ties by the smallest integer bit mask, block one in the least significant bit. The number of potentially useful states grows quickly with the number of profiles.

On the Horgan data, six block widths, two reserve multipliers and three attenuation settings give 36 joint exercises. Only two improved on the union of separately optimized reports using the stated tie rule. The total count across exercises fell from 121 to 119. Other tie rules may give different unions. All 2,916 small weighted comparisons passed. This pilot gives a weaker reason to prioritize the project. The next test should compare the optimum with the best possible union over all independently optimal ties, charging realistic costs for reporting each profile.

[Reserve-aware relay assistance](https://www.sciencedirect.com/science/article/pii/S1573427726000378) and [ITU-T dependability assessment](https://www.itu.int/rec/T-REC-Y.3833-202512-I/en) motivate multiple service levels. Neither source establishes priority for the proposed optimization. The literature search was targeted and cannot rule out equivalent formulations in related areas.

## Reproduction

First [download the seven pinned files](../REPLAY.md) into the project’s inputs folder. Run these commands in the prospects subdirectory with Python 3.12. The input readers check the original SHA-256 digests, with CRLF normalized for the Horgan file. The programs use rates or counts only, with no key values.

```sh
python3 -B test_demand_bounds.py
python3 -B irregular.py ../inputs | cmp - irregular.json
python3 -B demand_demo.py --csv ../inputs/characterisation_perturbation_baseline.csv | cmp - demand_demo.json
python3 -B inventory_gaps.py --input ../inputs/3b_1.txt | cmp - inventory_gaps.json
python3 -B shared_reports.py --csv ../inputs/characterisation_perturbation_baseline.csv | cmp - shared_reports.json
```
