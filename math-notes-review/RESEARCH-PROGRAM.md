# Information Sufficiency Under Resource Constraints

Edgar Uribe · Mathematical research program · 23 December 2026

**How little evidence can a system retain and still make the right decision for every history its operating rules allow?**

[Paper 17 · How Many States Does a Recovery Test Need?](17-finite-telemetry/main.pdf) · [Test suite](verify-program.py) · [Prior research](17-finite-telemetry/PRIOR-WORK.md) · [Publication priorities](PUBLICATION-PLAN.md)

A backup system might report 95% successful restores. The decision may require 95% in **each** class, before a specific deadline, with successful application validation. A fleet average loses the class distinction. A job duration can omit validation. An exact reconstruction of either report can still yield the wrong operational conclusion.

The program asks which information prevents that error and what it costs to retain. It covers number theory, matrix theory, operations research and defensive security testing. The immediate application is authorized recovery of encrypted records. None of the studies estimates the difficulty of breaking encryption.

## Current study

**[20 · Can a Missing Interoperability Report Be Recovered?](20-interop-matrices/main.pdf)** · [SQLite collector and code](20-interop-matrices/) · [Prior work](20-interop-matrices/PRIOR-WORK.md) · [Verify](verify-interop.py)

The 28 counters recover every route after any three losses. With four losses a release decision can outlive the full table. The lab separates 1,600 successful authenticated reads from 306 deliberate policy exclusions across five interfaces.

## Related work on repeated inspections

[19 · When Should a Restore Drill Revisit the Same Records?](19-repeat-audits/main.pdf) · [Diagnostic and experiments](19-repeat-audits/) · [Prior work](19-repeat-audits/PRIOR-WORK.md) · [Verify](verify-repeat.py)

The question now includes the cost of deciding what to sample twice. With no persistence premise, independent optimal draws are minimax. For a frozen 80-record inventory the best coordinated schedule reduces worst misses by a factor of about 696 at fixed daily budgets. That factor disappears under complete turnover. These are calculated probabilities for five failures per date.

In the same example, complete archive totals plus one bit indicating whether any failed identity persists always determine which of two schedules had the lower risk. The bit does not recover the risk difference. A separate theorem distinguishes the chance of approving a drill and missing a fault from the chance of a miss among approved drills. The experiment includes 20,032 campaigns on one local encrypted fixture. A second sampler run is reported alongside a discrepancy in the first.

## Related work on delayed reports

[18 · When Is a Delayed Count Enough?](18-delayed-counts/main.pdf) · [Three runs and proofs](18-delayed-counts/) · [Prior work](18-delayed-counts/PRIOR-WORK.md) · [Verification](verify-delayed.py)

Paper 18 classifies binary-counter costs for two quota families and measures how long a collector waits for evidence it already has. In the 240-cohort follow-up, exact use of partial rows moved 94 decisions to an earlier message. All 30 unresolved cohorts admitted both a pass and a failure. These results concern a controlled experiment on one host.

## Five starting points and subsequent studies

| Starting study | Decision | What changes when evidence is limited |
|---|---|---|
| [13 · Key retirement](13-key-retirement/main.pdf) | Can all retained records move to a supported key path on time? | An incomplete inventory or an unverified destination invalidates a schedule certificate. |
| [16 · Standby delivery](16-recovery-capacity/main.pdf) | How much extra capacity must be bought? | Identical total credits can support different guarantees when the rate or the timing of outage disclosure changes. |
| [12 · Quorum measurements](12-quorum-risk/main.pdf) | Which approval placements can be compared? | The dimension of the requested decisions beyond the baseline determines how many additional exact linear readings are needed. |
| [15 · Recovery timers](15-joint-telemetry/main.pdf) | Can separate records certify a deadline? | The answer depends on alignment, the permitted phase grouping and whether a historical result or a future probability is requested. |
| [10–11 · Checkpoint flagship](10-11-checkpoint-recovery/main.pdf) | How much useful work fits under a time and write cap? | Continuous estimates can miss the first integer quota that actually achieves the best reserve. |
| [17 · Additive quotas and timing reports](17-finite-telemetry/main.pdf) | How small can an exact, reversible summary be? | An optimal report for one final bit can still distinguish every passing count vector. Existing summaries can determine a particular percentile without determining the entire curve. |
| [18 · Delayed counts](18-delayed-counts/main.pdf) | Can the collector decide before full detail arrives? | The answer depends on the local rows still possible, the report arithmetic and the constraints linking workers. |
| [19 · Repeated inspections](19-repeat-audits/main.pdf) | Does avoiding repeat checks make a clean report more informative? | The answer can reverse when failed identities change even if every archive count stays the same. |
| [20 · Interoperability matrices](20-interop-matrices/main.pdf) | How many route totals can disappear? | Any three counters can disappear. With four losses, integer bounds and the assignment of counters to files can settle the result. |

### A common mathematical test

Let $H$ be a set of legal histories, $R$ the available evidence, $Q$ the requested answer and $C$ a specified cost. For the set of histories yielding a report $y$, form

$$
A(y)=\{Q(h):h\in H,\ R(h)=y\}.
$$

An empty set indicates inconsistent evidence. A singleton certifies the answer conditional on the model. More than one possible verdict calls for additional evidence or an explicit abstention. For a numerical quantity, report the smallest and largest attainable values and retain example histories at the extremes.

The design problem is to minimize $C(R)$ over permitted reports for which every reachable $A(y)$ is a singleton. The accounting unit must be named. A real-valued measurement, a bit, a write attempt and a day of advance notice are different resources. An operational comparison should vary one contract at a time and report the joint tradeoff when more than one changes.

## The mathematical result to take to review first

For class $i$, a validated count lies in $0,\ldots,L_i$ and must reach $r_i$. Collectors add fixed increments in a finite abelian group. The coordinator can undo a partial report using its inverse. Every count vector inside the box is legal, without additional side information.

Let $s_i=L_i-r_i+1$. Theorem 1 in Paper 17 gives the exact minimum number of states

$$
D=\prod_i s_i+\sum_i r_i\prod_{j\ne i}s_j
  =\det(\operatorname{diag}(s)+r\mathbf 1^T).
$$

The proof identifies a family of inputs that every valid report must distinguish. Reduction by the columns of the displayed matrix attains the bound. The implementation ranks representatives directly, so a table with $D$ entries is unnecessary.

**Why the result matters for security testing.** Every exact report in this class uniquely identifies all per-class counts when the test passes. The final consumer might only need a yes or no. Keep the mergeable state inside the approved audit boundary and publish only the required answer when that is the policy. A failed state may combine several causes. Diagnose a failure using retained, authorized evidence.

For eight classes with 100 attempts each and a 95-success quota, the quotient label needs 28 bits. Dense packing of the full vector takes 54. A nonreversible failure counter capped at six per class needs only 23 under a complete terminal manifest. A trusted final evaluator can transmit a single flag. These distinctions are necessary to decide whether an additive solution is worth building.

## First follow-up on a running service

[What Does a Recovery Total Tell Us?](17-finite-telemetry/live/main.pdf) · [Raw traces and code](17-finite-telemetry/live/) · [Prior comparisons](17-finite-telemetry/live/PRIOR-WORK.md) · [Verification](verify-live.py)

**Mathematics.** Theorem 7 proves that retaining an exact success total costs no extra reachable states precisely when the allowed miss counts agree. Theorem 9 separates abstract label width from the width of ordinary wrapping counters by one bit for an infinite family. Corollary 11 gives a decision rule for bounded total uncertainty, including when to abstain.

**Measured decision.** A local service recovered 12,000 generated, encrypted records twice. On the repeat, the 200 µs cutoff produced two clear cohorts with 791 timely successes. Only one passed every class quota. Timing produced the distinction without scripted delays. The window was chosen after the primary run. These are local observations with synthetic data, with no external deployment.

**Resource interpretation.** The carry representation used about one eighth of the general implementation's CPU time. Packed full counts still used less CPU, and plain words were fastest. The primary practical finding is the difference between two decisions hidden behind the same headline total.

## Three research tracks

### 1. Number theory and integer matrices

**Question.** How much does an implementation pay if the only available counters wrap at powers of two?

The exact group order permits an arbitrary group law. A 28-bit label need not implement native 28-bit addition. Paper 17 also establishes a separate word-width rule for timing profiles using the largest Smith invariant of a binomial matrix. The underlying determinant and residue-balance results have substantial precedent.

**Next experiment.** Paper 18 resolves the no-total case for any first class when the second requires two of four. Seek a criterion for arbitrary second quotas and for intervals beyond the width condition. For each small box, report the state gap, representative conversion time, correction cost and which inputs cannot be distinguished. Use invariant factors to separate lack of a representation from a poor choice of encoding. Retain the complete search space and independently check the lower bounds.

### 2. Evidence minimization and defensive testing

**Question.** When does storing overlapping aggregate reports preserve more than their designers intend?

The 25-microsecond timing reports from six local traces determine every four-way bin count. This concerns anonymous distributions. It does not identify requests, keys or people. At some other widths, hundreds of distinct curves survive but yield the same percentile.

**Next experiment.** Replicate the [three-worker service](18-delayed-counts/) on independently operated hosts. Measure each policy separately under matched traffic. Freeze test cohorts, grids, expiry dates and decision thresholds in advance. Use a second storage implementation and an independently operated host. Begin with the [seven synthetic validation tests](17-finite-telemetry/CONTRACT.md). Compare a direct validated-result counter, ordinary histograms, the reversible quota summary and the existing-report reconstruction. Record incorrect passes, incorrect failures, abstentions, duplicate detection, CPU, peak memory and wire bytes including metadata. Report both expected and observed totals. Never silently drop a failed attempt.

### 3. Guarantees for encrypted storage

**Question.** When is additional information worth more than extra standby service or additional writes?

For the particular Paper 16 inventory at rate 112, a day of reliable notice saves 160 modeled units with movable-only purchases and eight units with mixed purchases. Measure the cost of obtaining reliable notice before pricing it. Keep the two contracts separate.

**Next experiment.** Replay the nine one-loss calendars from Papers 13 and 16 against a supported test archive. Verify each synthetic replacement through the destination application from a fresh process. Include delayed service and a shared outage. Confirm a usable restore path before applying the checkpoint time budget. Treat incomplete dependencies and failed validation as unresolved migration evidence. No model output alone authorizes key destruction.

## Publication and evidence standards

| Claim | Current status | What could change the conclusion |
|---|---|---|
| The exact quota optimum is a useful new theorem | Proof, direct encoder, finite enumeration and targeted prior comparisons. Priority remains open. | An equivalent result in additive computation or a cheaper valid homomorphism under the identical model. |
| The report saves infrastructure resources | Fewer label bits in selected examples. No demonstrated fleet saving. | Full implementation costs, a lack of reversible corrections or a cheaper allowed counter design. |
| The empirical timing behavior generalizes | Six synthetic traces on one host, with one visit schedule and exploratory bins. | Independent replication across services, hardware, load and data distributions. |
| The measurements establish operational safety | Historical conclusions under a specified evidence contract only. | Missing cohorts, application checks, authorization dependencies or continuity evidence. |

**Publication strategy.** Keep the checkpoint synthesis as the scheduling manuscript. Lead the algebraic review with the group optimum and the information retained on a pass. Lead the applied evaluation with the end-to-end restore decision and its simpler baselines. Publish a separate follow-up only when it adds a distinct theorem or independently replicated result. All papers here are AI-assisted working papers awaiting author and external review.
