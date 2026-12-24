# Mathematics working papers

Edgar Uribe · 23 December 2026 · Pending author and independent review

This collection contains twenty-eight numbered working papers, a combined checkpoint study and a companion to Paper 17. The first questions were inspired by [Anthropic's original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9). The later studies develop questions raised by the earlier papers. Each starts with a mathematical problem, proves a result under stated assumptions and tests where that result would matter in a practical decision. The studies distinguish model calculations from reanalysis of published data. The consolidated checkpoint and revised retirement papers add local measurements with synthetic inputs. The revised quorum study reanalyzes public network timings.

## Information sufficiency under resource constraints

[Research program](RESEARCH-PROGRAM.md) · [17 · How Many States Does a Recovery Test Need?](17-finite-telemetry/main.pdf) · [Offline verification](verify-program.py)

The program connects the five priority studies below. Paper 17 gives the exact size of an additive report for simultaneous quotas and shows what it discloses when the test passes. The timing study checks 84 sets of reports from six synthetic traces. [Practical audit tests](17-finite-telemetry/CONTRACT.md) distinguish completed jobs from validated restores.

**[Companion to 17 · What Does a Recovery Total Tell Us?](17-finite-telemetry/live/main.pdf)** · 16 pages · [Live service, data and proof checks](17-finite-telemetry/live/) · [Verify both runs](verify-live.py)

The total can be retained at the minimum state count exactly when all classes allow the same number of misses. Ordinary binary addition sometimes needs one extra bit. Two local runs cover 24,000 generated encrypted records. In the repeat two cohorts each had 791 timely successes in 800 attempts and gave opposite quota decisions.

## Encryption infrastructure and matrix theory

[Check Papers 25–28 offline](verify-contracts.py) · [Evidence and replication guide](FIELD-VALIDATION.md) · 51 pages · AI-assisted working papers pending author and independent review

**[28 · How Many Counters Choose an Encrypted Storage Layout?](28-layout-rank/main.pdf)** · [Tools and observations](28-layout-rank/) · [Prior work](28-layout-rank/PRIOR-WORK.md)

For a 128-page model, 1,799 linear measurements select a cheapest layout for any prescribed count from 10 through 113. The optimized 16-chunk layout saved 43.97% of encrypted input on two training groups and 0.73% on held-out queries.

**[27 · Can One Cache Meet Every Proof Budget?](27-proof-contracts/main.pdf)** · [Tools and observations](27-proof-contracts/) · [Prior work](27-proof-contracts/PRIOR-WORK.md)

On a 441-entry manifest, six proof limits each attainable with 64 cached digests require 139 when combined. Meeting every individually optimized batch limit requires 145. A local signature fixture checks 2,205 batches.

**[26 · When Should Encrypted Storage Use Equal Chunks?](26-range-contracts/main.pdf)** · [Tools and observations](26-range-contracts/) · [Prior work](26-range-contracts/PRIOR-WORK.md)

Three sharp thresholds describe when equal chunks become optimal under uncertain demand. In 10,368 encrypted SQLite executions, retaining just the last chunk matched full query caching and reversed one layout ranking.

**[25 · When Does Restart Feedback Save Nonces?](25-restart-contracts/main.pdf)** · [Tools and observations](25-restart-contracts/) · [Prior work](25-restart-contracts/PRIOR-WORK.md)

With at least one lane able to complete both waves, timely labeled reports cut a 16-lane reservation from 16,384 to 4,096 positions. Reporting only the number of successes loses this gain. A local SQLite trial exercises 820 workers.

## Cryptography in running systems

[Verify all four working papers offline](verify-crypto.py) · 50 pages · AI-assisted manuscripts pending author and independent review

**[24 · Where Should a Verifier Cache Archive Hashes?](24-archive-proofs/main.pdf)** · [Lab and code](24-archive-proofs/) · [Prior work](24-archive-proofs/PRIOR-WORK.md)

On a 441-entry public manifest, moving 64 cached hashes lowers the worst proof for 64 records from 174 to 144 helper hashes. For consecutive windows the maximum instead rises from four to nine.

**[23 · How Much Extra Data Must an Encrypted Range Read Fetch?](23-encrypted-ranges/main.pdf)** · [Lab and code](23-encrypted-ranges/) · [Prior work](23-encrypted-ranges/PRIOR-WORK.md)

A planner limits the excess input for every aligned read. At 16 chunks the selected layout saved 19.80% of input on repeated demand but cost 14.74% more when popular regions moved. The local lab checked 82,992 encrypted range reads.

**[22 · How Many Approvals Survive Clock Uncertainty?](22-signed-approvals/main.pdf)** · [Lab and code](22-signed-approvals/) · [Prior work](22-signed-approvals/PRIOR-WORK.md)

Python and Node.js each verified 3,840 synthetic signatures. Of 192 changes, 120 met the quota at nominal times, 45 were guaranteed under a common uncertain offset and four under independent offsets.

**[21 · How Many Nonces Must a Restartable Writer Reserve?](21-nonce-reservations/main.pdf)** · [Lab and code](21-nonce-reservations/) · [Prior work](21-nonce-reservations/PRIOR-WORK.md)

A fixed reservation plan matches the worst-case guarantee of an adaptive scheduler under the stated exit model. A local SQLite exercise checks 300 workers and 31,496 authenticated round trips.

## Reports and inspections

**[20 · Can a Missing Interoperability Report Be Recovered?](20-interop-matrices/main.pdf)** · [SQLite collector and code](20-interop-matrices/) · [Prior work](20-interop-matrices/PRIOR-WORK.md) · [Verify](verify-interop.py)

The 28 counters recover every route after any three losses. With four losses a release decision can outlive the full table. The lab separates 1,600 successful authenticated reads from 306 deliberate policy exclusions across five interfaces.

**[19 · When Should a Restore Drill Revisit the Same Records?](19-repeat-audits/main.pdf)** · [Run the diagnostic](19-repeat-audits/) · [Prior work](19-repeat-audits/PRIOR-WORK.md)

In an 80-record model, 157 of 192 aligned archive-count summaries support opposing schedule rankings. Recording whether any failed identity persisted settles every comparison in that example. The study includes 20,032 two-date drills over generated encrypted records.

**[18 · When Is a Delayed Count Enough?](18-delayed-counts/main.pdf)** · [Code, observations and proofs](18-delayed-counts/) · [Prior research](18-delayed-counts/PRIOR-WORK.md)

Two 63-state quota policies require different binary counter widths. A three-worker experiment checks when incomplete evidence forces a decision. The revised collector reaches 94 decisions earlier in the 240-cohort follow-up run.

## Publication priorities

[Read the three addenda and verification plan](PUBLICATION-PLAN.md) · [Run the new checks](verify-recovery.py)

1. **Encryption infrastructure.** Start with [13 on key retirement](13-key-retirement/main.pdf), then [16 on standby contracts](16-recovery-capacity/main.pdf). The rate, price and reliability of standby delivery determine which plan is feasible.
2. **Fundamental linear algebra.** Read [12 on quorum measurements](12-quorum-risk/main.pdf) alongside [15 on recovery timing](15-joint-telemetry/main.pdf). The key question is how many exact measurements are needed beyond a specified report.
3. **Mathematical publication.** The [10–11 synthesis](10-11-checkpoint-recovery/main.pdf) is the main checkpoint manuscript. The addendum treats integer ties in the optimal write limit. Section 9 of Paper 15 adds random protected recovery time.

The new papers use local measurements with synthetic inputs. No deployment, external replication or publication priority is claimed.

## Encrypted recovery and linear algebra

| Decision | Working paper | New evidence and method |
|---|---|---|
| Can the job finish after an interrupted write? | [10–11 · Adaptive Checkpointing Under Write Budgets](10-11-checkpoint-recovery/main.pdf) · 45 pages | An inverse scheduler and a rank-two layout calculation. [144 encrypted round trips](10-11-checkpoint-recovery/local.csv) and [audit](10-11-checkpoint-recovery/AUDIT.md). |
| Can existing monitoring compare approval placements? | [12 · How Much Failure Telemetry Does a Quorum Need?](12-quorum-risk/main.pdf) · 28 pages | A dimension formula for additional measurements. [Network timings and code](12-quorum-risk/) separate the cost of learning all 67 policies from deciding a single comparison. |
| Can old keys leave service on time? | [13 · The Cost of Retiring Encryption Keys on Time](13-key-retirement/main.pdf) · 31 pages | Integer capacity certificates compare fixed and movable support. [Local timings](13-key-retirement/local_trial.csv) include post-migration recovery. |

For a restore decision, establish that every retained image has a supported replacement key path. Check which approved services can respond by the deadline. Then time the complete recovery, including data reconstruction, authorization and validation. None of these calculations estimates the security strength of an encryption algorithm.

Use the combined study for new citations. The original 10 and 11 remain below as historical working papers and supply the reproducible baseline. The two-pass revision notes cover [checkpointing](10-11-checkpoint-recovery/PRIOR-REVISION.md), [quorum measurements](12-quorum-risk/PRIOR-REVISION.md) and [retirement](13-key-retirement/PRIOR-REVISION.md). The studies are AI-assisted and await external review. Run all relevant offline checks with `python3 -B verify-revisions.py`.

## Original note selection

Start with [the cost of retiring encryption keys](13-key-retirement/main.pdf) and [the evidence from a clean restore drill](14-restore-audits/main.pdf). The [two-pass prior-work comparison](PRIOR-WORK-7.md) explains which ideas have precedents. The [222-note register](screening-7.csv) records how the sources were screened.

Earlier comparisons cover [papers 11 and 12](PRIOR-WORK-6.md) ([screening](screening-6.csv)), [papers 9 and 10](PRIOR-WORK-5.md) ([screening](screening-5.csv)), [papers 7 and 8](PRIOR-WORK-4.md) ([screening](screening-4.csv)), [papers 5 and 6](PRIOR-WORK-3.md) ([screening](screening-3.csv)) and [papers 3 and 4](PRIOR-WORK-2.md) ([screening](selection.csv)).

## 1. Optimal Bernoulli Schedules for the Boolean OR Function

[PDF, 9 pages](01-singleton-schedules/main.pdf) · [LaTeX](01-singleton-schedules/main.tex) · [Code and tables](01-singleton-schedules) · [Note 209](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real/README.md)

The paper derives the leading cost and limiting distribution of independent sampling rates under varying error targets. The theorem assumes the population ceiling and the negative logarithm of the allowed error both diverge. It concerns the singleton construction, with no claim of a better unrestricted degree bound.

For a slotted channel with at most 4,096 simultaneous stations and a one-in-a-million failure target, the finite calculation rules out fewer than 95 slots. A tested list uses 165. Interleaving those rates cuts mean full-load delay from 127.18 to 12.43 slots. A 5% chance of losing a clear packet makes the original list miss the target. A separate construction accounts for this loss.

- [36 schedule comparisons](01-singleton-schedules/bench.csv) cover deadline, attempts and latency.
- [Nine integer lower bounds](01-singleton-schedules/dual.csv) apply to all real rates in the stated model.
- [Eight stress cases](01-singleton-schedules/stress.csv) cover ordering, loss and overload.

## 2. Averaging Copy Penalties in Quantum Entropy Inequalities

[PDF, 11 pages](02-entropy-symmetry/main.pdf) · [LaTeX](02-entropy-symmetry/main.tex) · [Code and tables](02-entropy-symmetry) · [Note 220](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality/README.md)

Averaging and a bound on the cost of changing representatives give a smaller coefficient for the same 28-register inequality. Starting with the intermediate theorem in the release's Lean source gives 1,190.7 in place of the displayed 100,000. The stronger value 1.7 **depends on a separate preprint by Peng**. No claim of optimality or independent formal verification is made.

The laboratory study shows how to check signed conditional entropies, recognize when a simpler estimate wins and propagate uncertainty in 122 marginal entropies. A small residual can be explained by measurement error. Purity alone is insufficient to recover the input entropies.

- [Exact coefficient checks](02-entropy-symmetry/certificates.py) cover the symbolic reductions and the formal witness.
- [Eight analytic states](02-entropy-symmetry/examples.csv) include GHZ blocks, a Bell pair and noisy classical registers.
- [Seven uncertainty levels](02-entropy-symmetry/uncertainty.csv) show how conservative error estimates change with precision.

## 3. Noise and Storage Limits for Balanced Two-Read Measurements

[PDF, 12 pages](03-balanced-readouts/main.pdf) · [LaTeX](03-balanced-readouts/main.tex) · [Code and tables](03-balanced-readouts) · [Note 206](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000206-real-ldc-superpolynomial-length/README.md)

Two linear measurements can cancel an unknown common baseline. The bank must also spread each target's requests across many settings. For $k$ coordinates and an integer support size $s$, the exact minimum bank at the variance floor contains $2^s k/\gcd(k,s)$ rows. The paper gives the weighted equality conditions, a stability estimate and a sharp outage rule.

In a twelve-channel model, four active coordinates give 48 rows at minimum noise. If two rows can be unavailable and at most 5% of pairs may touch them, maintaining that noise floor takes **240 independently addressable rows**. At 20 samples per second, a full scan rises from 2.4 to 12 seconds before switching delays. The noise inputs come from Texas Instruments. The fixture and timing are modeled.

- [78 catalogs](03-balanced-readouts/supports.csv) and [21 translated banks](03-balanced-readouts/stability.csv) test the mathematical identities.
- [108 converter cases](03-balanced-readouts/converter.csv), [112 drift scenarios](03-balanced-readouts/scenarios.csv) and [72 outage decisions](03-balanced-readouts/availability.csv) test the operating assumptions.

## 4. Shared Noise and the Cost of Random Parity Simulation

[PDF, 12 pages](04-shared-noise/main.pdf) · [LaTeX](04-shared-noise/main.tex) · [Code and tables](04-shared-noise) · [Note 208](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/README.md)

An environment shared by every block of an input can change whether a randomized parity rule exactly reproduces the output law. The paper gives a criterion for the exact uniform error, a second certificate when coefficient signs change, sharp bounds given mean and variance, and an explicit [sampler](04-shared-noise/sampler.py).

With a one-in-a-million bypass rate and 16 three-input blocks, a model that redraws the environment per block misses by up to **0.583 parts per million**. The best signed-parity mixture reduces this to **0.355**. The improvement changes the decision for a 0.4 ppm budget but leaves little room for calibration error. Every bypass rate here is hypothetical.

- [200 moment cases](04-shared-noise/moments.csv) and [120 two-state channels](04-shared-noise/rare.csv) compare exact simulation and approximation.
- [Every input type for seven sizes](04-shared-noise/patterns.csv) and [detection thresholds](04-shared-noise/trials.csv) test the risks of validation by random samples alone.

## 5. Ambiguity in Cyclic Records with a Minimum Transition Spacing

[PDF, 14 pages](05-cyclic-records/main.pdf) · [LaTeX](05-cyclic-records/main.tex) · [Code and tables](05-cyclic-records) · [Note 181](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000181-shift-conjugacy-decidable/README.md)

Can a receiver recover an entire record from delayed comparisons? The paper counts available changes in circular binary records where adjacent transitions are forbidden. It derives a Poisson limit for ambiguity, a separate limit for optimal reconstruction and an exact reference budget for guaranteed recovery.

At width 128, the uniform model needs 32 passes to meet a one-per-million ambiguity budget. Giving each additional transition 90% of its original relative weight makes the same setting miss that target. A ranked **89-bit reference** guarantees recovery from clean observations at every pass count. The paper prices a fallback when the original remains available.

- [Exhaustive results](05-cyclic-records/exact.csv) cover 1,118,091 source and lag combinations. [24 pass thresholds](05-cyclic-records/thresholds.csv) use integer comparisons.
- [52 weighted scenarios](05-cyclic-records/skew.csv) and [409 label budgets](05-cyclic-records/labels.csv) show where a different source or a few extra bits change the decision.
- [Reference encoder](05-cyclic-records/reference.py) and [receiver check](05-cyclic-records/multiplicity.py) implement the two operating choices.

## 6. Optimal Random Tests for a Paired Hyperplane Cover

[PDF, 13 pages](06-private-witnesses/main.pdf) · [LaTeX](06-private-witnesses/main.tex) · [Code and tables](06-private-witnesses) · [Note 218](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/README.md)

A test pattern exposes a missing detector when that detector alone would have fired. The paper proves a fixed-deadline balancing result for independent pairs, locates the optimal mismatch probability and certifies minimum integer test counts. A historical seven-weight hardware menu provides a practical comparison.

At 32 pairs, 99% coverage takes **687 patterns** with tuned stationary independent excitation. Restricting each independent input to the seven weights raises the minimum to 77,661. Direct selection guarantees coverage in 33. One half-visible local detector raises the tuned setting's requirement to 824. These figures describe test lists under a model, without estimating the probability a shipped device is defective.

- [75 certified optima](06-private-witnesses/optimality.csv) compare achievable counts and universal lower bounds within the stationary class.
- [114 deadlines](06-private-witnesses/deadlines.csv), [85 stress cases](06-private-witnesses/stress.csv) and [34 limit comparisons](06-private-witnesses/limit.csv) separate fixed counts, random deadlines and approximate limits.

## 7. The Exact Cost of Reading a Finite Majority

[PDF, 16 pages](07-sequential-majority/main.pdf) · [LaTeX](07-sequential-majority/main.tex) · [Code and tables](07-sequential-majority) · [Note 151](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas/README.md)

How early can an ensemble return its final vote? The paper uses an ordering of absolute leads to identify the worst expected reading cost and decision error. It computes an exact tradeoff by mixing two policies at the outset, with a separate version for a hard deadline.

With 127 votes, a guaranteed lead of at least 31 and a 1% disagreement limit, the optimal worst-case mean is **26.91 reads**, compared with 51.18 for the best randomized length chosen before observing votes. On held-out inputs from the Wine dataset, 24 of 178 vote lists violated that margin. Their inclusion raised overall expected disagreement to 1.57%. Agreement with the full ensemble and accuracy against labels are separate outcomes.

- [64 designs](07-sequential-majority/designs.csv), [exact certificates](07-sequential-majority/certificates.csv) and [1,199 segments](07-sequential-majority/frontier.csv) show the cost across budgets.
- [87 deadline calculations](07-sequential-majority/CAPS.md) distinguish average work from the last possible read.
- [The Wine experiment](07-sequential-majority/WINE.md) includes an offline evaluation and a reproducible five-fold refit.

## 8. Robust Angle Design for Cascaded Polarizers

[PDF, 18 pages](08-polarizer-stacks/main.pdf) · [LaTeX](08-polarizer-stacks/main.tex) · [Code and tables](08-polarizer-stacks) · [Note 191](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable/README.md)

How much light can a sequence of imperfectly aligned polarizers transmit? The paper derives a sharp geometric-mean guarantee for dependent errors and separately optimizes minimum power. For a 90° turn at 98% aligned transmission, five degrees of mounting uncertainty move the best count from eleven gaps to seven under the geometric criterion.

In one deliberately uneven tolerance profile, optimizing the geometric mean leaves the weakest assembly at 24.57% of normalized power. Optimizing the minimum raises it to **26.75%**. A detector requiring 25% changes the design decision. The numerical guarantee assumes ideal projection after accounting for insertion loss. Residual coherent leakage can be large enough to matter.

- [2,170 modeled configurations](08-polarizer-stacks/grid.csv), [70 count searches](08-polarizer-stacks/optima.csv) and [72 bias cases](08-polarizer-stacks/means.csv) quantify sensitivity.
- [34 certified bounds](08-polarizer-stacks/RIGOROUS.md) and [an unequal-radius counterexample](08-polarizer-stacks/FLOOR.md) test the minimum-power calculation.
- [A laboratory sweep](08-polarizer-stacks/SWEEP.md) checks angular response. [66 coherent examples](08-polarizer-stacks/extinction.csv) examine the limits of the idealized model.

## 9. Exact Decisions from Partially Read Attention Blocks

[PDF, 20 pages](09-certified-attention/main.pdf) · [LaTeX](09-certified-attention/main.tex) · [Code and tables](09-certified-attention) · [Note 140](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/README.md)

With a known sum of attention scores on a page, the worst mass of a candidate and best mass of each rival are simultaneously attainable. The paper solves the corresponding signed optimization problem and compares two ways to select the next page. A two-key construction shows why protection against a fixed baseline and a constant price ratio to the best realized certificate can conflict.

On 297 handwritten-digit queries, one label-grouped adaptive setting used **75.36% fewer logical bytes** than scanning all 1,500 keys. Another layout skipped 94.91% of payload but increased cold traffic by 10.05%. Batching can favor a full scan. These are modeled transfers. The predictions are compared with the same full classifier and separately with the recorded labels.

- [The numerical study](09-certified-attention/scalar.csv) compares 336 exact output intervals for signed values.
- [The retrieval study](09-certified-attention/DIGITS.md) checks 53,460 decisions with three initial readers. [Adaptive routing](09-certified-attention/ROUTING.md) compares 3,564 paired settings.
- [Shared batches](09-certified-attention/batch.csv) show when the extra summary no longer pays for itself.

## 10. Checkpointing Under Deadlines and Write Budgets

Original version · [Combined paper](10-11-checkpoint-recovery/main.pdf)

[PDF, 21 pages](10-replay-budgets/main.pdf) · [LaTeX](10-replay-budgets/main.tex) · [Code and tables](10-replay-budgets) · [Note 162](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md)

How often should a training job save its state when even a failed save consumes one of a limited number of write requests? The paper derives a balancing result for fixed plans, an optimal policy that adapts after an interruption, and a reserve calculation for any specified number of failures. With a fixed positive interruption budget and fixed save and restore costs, a fixed write cap forces the reserve to grow linearly with work. Sufficient write capacity permits square-root growth.

In a scenario with 180 useful minutes, eight admitted writes and a 228-minute reservation, adaptive replanning raises the modeled chance of finishing **from 61.17% to 75.07%**. Adding six minutes to each recovery lowers the optimized probability to 66.44%. Published observations inform the scales. This is a calculation for a hypothetical job.

- [549 deadline and write-budget settings](10-replay-budgets/frontier.csv) compare fixed schedules with adaptive planning.
- [Worst-case reserves](10-replay-budgets/reserve.csv) and [combined requirements](10-replay-budgets/guarded.csv) distinguish a hard guarantee from the probability of finishing.
- [Timing sensitivity](10-replay-budgets/timing.csv) and [changed hazards](10-replay-budgets/shift.csv) examine whether a decision survives incorrect assumptions.

## 11. The Critical Write Budget for Checkpoint Recovery

Original version · [Combined paper](10-11-checkpoint-recovery/main.pdf)

[PDF, 21 pages](11-critical-checkpoints/main.pdf) · [LaTeX](11-critical-checkpoints/main.tex) · [Solver and tests](11-critical-checkpoints) · [Note 162](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md)

Paper 10 left open how the extra time needed for recovery changes when the write quota grows with the square root of the work-to-save ratio. The new paper proves a finite error bound and a power law for the last writes before saturation. With two interruptions the exponent is $(5+\sqrt5)/2$.

In a three-hour scenario informed by public storage timings, 28 write attempts miss a 21-minute reserve and 29 meet it by two seconds. Increasing save time from 12 to 15 seconds raises the minimum to 35. See [3,636 finite scheduling cases](11-critical-checkpoints/scenarios.csv), [464 rigorous intervals](11-critical-checkpoints/enclosures.csv) and [the admission tool](11-critical-checkpoints/plan.py). The storage measurements provide cost scales. The guarantee requires bounds on actual durations.

## 12. How Much Failure Telemetry Does a Quorum Need?

[PDF, 28 pages](12-quorum-risk/main.pdf) · [LaTeX](12-quorum-risk/main.tex) · [Code and tests](12-quorum-risk) · [Note 201](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit/README.md)

A 24-site model with 1% marginal failure and pairwise independence allows a seven-member majority to fail between zero and 214.04 times per million on average. Full independence gives 0.342. With identical measured pair statistics, moving from three replicas to seven can either help or hurt. The paper derives the full range of disagreement at a fixed mean and optimizes which local counters to retain.

The [population-size study](12-quorum-risk/extension.csv) shows how the worst case changes when a panel must fit a larger exchangeable fleet. See [attaining distributions](12-quorum-risk/independence.csv), [counter designs](12-quorum-risk/design.csv) and [missing-data sensitivity](12-quorum-risk/erasures.csv). The applied study uses 491 public cloud impact groups as hypothetical stress cases. Regional mentions alone cannot measure service downtime.

## 13. The Cost of Retiring Encryption Keys on Time

[PDF, 31 pages](13-key-retirement/main.pdf) · [LaTeX](13-key-retirement/main.tex) · [Solver and tests](13-key-retirement) · [Note 14](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md)

Even a year without outages can require the most maintenance work when a finite loss allowance must remain available. The paper proves the least work required at every time, derives the price of reliable advance notice and shows how to repair an infeasible calendar.

A 480,000-record scenario fails five rolling checks despite sufficient annual capacity. Two extra shifts repair it at the minimum possible added capacity under the specified ceiling. See [the daily plans](13-key-retirement/plans.csv), [calendar sensitivity](13-key-retirement/calendars.csv) and [single-snapshot sampling bounds](13-key-retirement/audit-scale.csv). The service rates are illustrative. A renewal must genuinely replace the historical restore dependency.

## 14. What Does a Clean Restore Drill Certify?

[PDF, 22 pages](14-restore-audits/main.pdf) · [LaTeX](14-restore-audits/main.tex) · [Solver and tests](14-restore-audits) · [Note 204](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy/README.md)

A drill on 80 units in ten archives can miss five failed units with worst-case probability 5.1247% under the best fixed depth profile. Randomizing the depth profile lowers the optimum to 4.6972% under the same budget. If one result is lost uniformly and a clean report is still allowed, even the best redesigned procedure exceeds 5%.

See [all profile checks](14-restore-audits/profiles.csv), [budget and reporting sensitivity](14-restore-audits/budget.csv) and [partial-pattern bounds](14-restore-audits/hierarchy.csv). The probabilities describe how often the specified drill would certify an inventory with at least five failed units. They do not give the probability that an inventory is healthy after a clean report.

## 15. What Separate Timers Reveal About Encrypted Recovery

[PDF, 19 pages](15-joint-telemetry/main.pdf) · [Code and data](15-joint-telemetry/) · [Prior research](15-joint-telemetry/REVIEW.md) · [Independent checks](15-joint-telemetry/AUDIT.md)

A common phase partition lets multiple policies share a set of deadline readings. In one example changing the partition increases the required count from seven to 77. A separate study of 2,304 authenticated restores shows when one size bit per stage can certify a historical deadline target. The prospective checkpoint guarantee requires a conditional bound at every incident.

## 16. How Fast Must Standby Service Arrive?

[PDF, 22 pages](16-recovery-capacity/main.pdf) · [Code and data](16-recovery-capacity/) · [Prior research](16-recovery-capacity/PRIOR-WORK.md) · [Mixed purchases](16-recovery-capacity/mixed.py)

The archive example needs 288 movable credits at 112 per date with same-day information, or 224 with one date of notice. Allowing fixed purchases alongside movable credits changes how much that notice is worth. The study includes 81,920 verified local synthetic envelope replacements and a counterexample with arbitrarily long required notice.

## 17. How Many States Does a Recovery Test Need?

[PDF, 17 pages](17-finite-telemetry/main.pdf) · [Proof checks and measurements](17-finite-telemetry/) · [Prior research](17-finite-telemetry/PRIOR-WORK.md)

For eight classes requiring 95 successes in 100 attempts each, an optimal additive state uses 28 bits versus 54 for the packed count vector. Every passing additive state determines the entire vector. A separate Smith normal form argument gives the extra precision required to transfer deadline readings between policies. The historical experiments compare a particular decision, a curve and a joint timing table.

## 18. When Is a Delayed Count Enough?

[PDF, 18 pages](18-delayed-counts/main.pdf) · [Code and traces](18-delayed-counts/) · [Two prior-work searches](18-delayed-counts/PRIOR-WORK.md) · [Checks](verify-delayed.py)

The paper extends the binary counter theorem with and without an exact total. It derives a sharp shortfall certificate for partial worker reports and checks a decoder on 15,120 synthetic encrypted records. In the final run, 210 cohorts were decidable and 30 admitted both outcomes.

## 19. When Should a Restore Drill Revisit the Same Records?

[PDF, 21 pages](19-repeat-audits/main.pdf) · [Schedules and evidence](19-repeat-audits/) · [Partial report diagnostic](19-repeat-audits/diagnose.py) · [Two prior-work checks](19-repeat-audits/PRIOR-WORK.md) · [Verifier](verify-repeat.py)

A discrete moment test gives the persistence threshold for pooled sampling. The clustered study prices a hard budget on each date. In the 80-record example, the frozen optimum misses 3.17 per million campaigns. Allowing all five failed identities to move raises that calendar's worst risk to 3,764.61 per million. Independent optimal draws give 2,206.33 at either extreme. These are model probabilities. The local database run checks the implementation and retains an unexpected sampling deviation.

## 20. Can a Missing Interoperability Report Be Recovered?

[PDF, 17 pages](20-interop-matrices/main.pdf) · [Lab](20-interop-matrices/lab/) · [Recover a report](20-interop-matrices/) · [Prior research](20-interop-matrices/PRIOR-WORK.md)

Counter placement changes which bounded tables can be recovered. Grouping 28 counters into seven batches raises the guaranteed number of tests per route under one batch loss from 13 to 243. Under nested policies, the optimal grouping for the ordered model reaches 520. Both optima are specific to the published matrix.

## 21. How Many Nonces Must a Restartable Writer Reserve?

[PDF, 13 pages](21-nonce-reservations/main.pdf) · [Run the experiment](21-nonce-reservations/) · [Check the math](21-nonce-reservations/verify.py) · [Prior work](21-nonce-reservations/PRIOR-WORK.md)

Guaranteed progress changes the exact sequence budget. A fixed list matches an adaptive scheduler under the model.

## 22. How Many Approvals Survive Clock Uncertainty?

[PDF, 13 pages](22-signed-approvals/main.pdf) · [Run the experiment](22-signed-approvals/) · [Check the math](22-signed-approvals/verify.py) · [Prior work](22-signed-approvals/PRIOR-WORK.md)

The answer can depend on which clocks share a correction, even with the same signed receipts.

## 23. How Much Extra Data Must an Encrypted Range Read Fetch?

[PDF, 12 pages](23-encrypted-ranges/main.pdf) · [Run the experiment](23-encrypted-ranges/) · [Check the math](23-encrypted-ranges/verify.py) · [Prior work](23-encrypted-ranges/PRIOR-WORK.md)

Endpoint counts suffice for workload pricing. A separate bound covers every aligned range.

## 24. Where Should a Verifier Cache Archive Hashes?

[PDF, 12 pages](24-archive-proofs/main.pdf) · [Run the experiment](24-archive-proofs/) · [Check the math](24-archive-proofs/verify.py) · [Prior work](24-archive-proofs/PRIOR-WORK.md)

Unequal blocks reduce the worst batch cost but can raise the cost of single records and contiguous windows.

## 25. When Does Restart Feedback Save Nonces?

[PDF, 13 pages](25-restart-contracts/main.pdf) · [Run the experiment](25-restart-contracts/) · [Check the math](25-restart-contracts/verify.py) · [Prior work](25-restart-contracts/PRIOR-WORK.md)

A shared completion guarantee across waves gives timely identities value. Late reports erode the advantage.

## 26. When Should Encrypted Storage Use Equal Chunks?

[PDF, 13 pages](26-range-contracts/main.pdf) · [Run the experiment](26-range-contracts/) · [Check the math](26-range-contracts/verify.py) · [Prior work](26-range-contracts/PRIOR-WORK.md)

The universal switch to equal widths depends on which requests are possible. Caching can reverse an uncached choice.

## 27. Can One Cache Meet Every Proof Budget?

[PDF, 14 pages](27-proof-contracts/main.pdf) · [Run the experiment](27-proof-contracts/) · [Check the math](27-proof-contracts/verify.py) · [Prior work](27-proof-contracts/PRIOR-WORK.md)

Independent optimizations can substantially understate the joint storage requirement. The solver prices both a larger cache and a relaxed bandwidth limit.

## 28. How Many Counters Choose an Encrypted Storage Layout?

[PDF, 11 pages](28-layout-rank/main.pdf) · [Run the experiment](28-layout-rank/) · [Check the math](28-layout-rank/verify.py) · [Prior work](28-layout-rank/PRIOR-WORK.md)

One fewer measurement is required to choose an optimum than to report every price. One more scalar extends the price report across chunk counts.

## Reading the numerical bounds

The two integers labelled `upper_units` and `scale` in the slot study represent the per-rate upper bound $D_u$. The last column is the resulting integer lower bound on slots.

The entropy paper rounds the trace-distance thresholds to three significant digits. For a strict 0.01-bit tolerance, round **down** before using a threshold. In particular, use $4.66 \times 10^{-9}$ or smaller for the averaged Lean comparison. The calculated crossing is about $4.66794 \times 10^{-9}$. Rounding it to $4.67 \times 10^{-9}$ for display would give a tolerance slightly above 0.01 if used as an input.

## Reproduction

Run the following from this directory with Python 3.11 or later, without optimization. Testing needs only the standard library.

```sh
python3 -B verify-contracts.py # papers 25–28, SQLite, proof limits and exact ranks
python3 -B verify-crypto.py    # papers 21–24, local observations and mathematical checks
python3 -B verify-interop.py   # paper 20, interoperability matrices and grouped losses
python3 -B verify-repeat.py    # paper 19, calendar proofs, records and partial reports
python3 -B verify-delayed.py   # paper 18, all three runs and proof checks
python3 -B verify-program.py   # paper 17 and security validation
python3 -B verify-live.py      # companion, both service runs and CPU study
python3 -B verify-recovery.py  # addenda and papers 15 and 16
python3 -B verify-revisions.py # combined 10–11 and revisions of 12 and 13
python3 -B verify.py          # papers 1 and 2
python3 -B verify-next.py     # papers 3 and 4
python3 -B verify-third.py    # papers 5 and 6
python3 -B verify-fourth.py   # papers 7 and 8
python3 -B verify-fifth.py    # papers 9 and 10
python3 -B verify-sixth.py    # papers 11 and 12
python3 -B verify-seventh.py  # papers 13 and 14
```

To rebuild the PDFs with Tectonic, keep the directory structure. The combined study also reads figures from the original 10 and 11 directories. Rebuilding a PDF may change its byte hash.

```sh
python3 -B figures.py
python3 -B figures-next.py
python3 -B figures-third.py
python3 -B figures-fourth.py
python3 -B 09-certified-attention/figures.py
python3 -B 10-replay-budgets/study.py --check
tectonic 01-singleton-schedules/main.tex
tectonic 02-entropy-symmetry/main.tex
tectonic 03-balanced-readouts/main.tex
tectonic 04-shared-noise/main.tex
tectonic 05-cyclic-records/main.tex
tectonic 06-private-witnesses/main.tex
tectonic 07-sequential-majority/main.tex
tectonic 08-polarizer-stacks/main.tex
tectonic 09-certified-attention/main.tex
tectonic 10-replay-budgets/main.tex
tectonic 11-critical-checkpoints/main.tex
tectonic 12-quorum-risk/main.tex
tectonic 13-key-retirement/main.tex
tectonic 14-restore-audits/main.tex
tectonic 10-11-checkpoint-recovery/main.tex
tectonic 15-joint-telemetry/main.tex
tectonic 16-recovery-capacity/main.tex
tectonic 17-finite-telemetry/main.tex
tectonic 17-finite-telemetry/live/main.tex
tectonic 18-delayed-counts/main.tex
tectonic 19-repeat-audits/main.tex
tectonic 20-interop-matrices/main.tex
tectonic 21-nonce-reservations/main.tex
tectonic 22-signed-approvals/main.tex
tectonic 23-encrypted-ranges/main.tex
tectonic 24-archive-proofs/main.tex
tectonic 25-restart-contracts/main.tex
tectonic 26-range-contracts/main.tex
tectonic 27-proof-contracts/main.tex
tectonic 28-layout-rank/main.tex
```

[Checksums](SHA256SUMS) · [Initial literature comparison](PRIOR-WORK.md) · [Seven earlier working papers](../crypto-notes-review/README.md)

ChatGPT assisted with research, proof development, writing and implementation. These are GitHub working papers. No arXiv endorsement, peer review, priority claim or cryptographic security conclusion is implied.
