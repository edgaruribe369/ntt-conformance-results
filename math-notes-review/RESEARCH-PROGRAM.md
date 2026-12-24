# Information Sufficiency Under Resource Constraints

Edgar Uribe · Mathematical research program · 23 December 2026

**How little evidence can a system retain and still make the right decision for every history its operating rules allow?**

[Paper 17 · How Many States Does a Recovery Test Need?](17-finite-telemetry/main.pdf) · [Test suite](verify-program.py) · [Prior research](17-finite-telemetry/PRIOR-WORK.md) · [Publication priorities](PUBLICATION-PLAN.md)

A backup system might report 95% successful restores. The decision may require 95% in **each** class, before a specific deadline, with successful application validation. A fleet average loses the class distinction. A job duration can omit validation. An exact reconstruction of either report can still yield the wrong operational conclusion.

The program asks which information prevents that error and what it costs to retain. It covers number theory, matrix theory, operations research and defensive security testing. The immediate application is authorized recovery of encrypted records. None of the studies estimates the difficulty of breaking encryption.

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

### Moving from the model to the database

Papers 26 and 28 implement this replication on SQLite with controlled queries over earlier public tables. The byte savings depend on reuse, the metadata allowance and the query groups used for selection. The [validation guide](FIELD-VALIDATION.md) explains what can be concluded, what would change the recommendation and what remains for external replication.

## Related work on interoperability matrices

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
| [21 · nonce reservations](21-nonce-reservations/main.pdf) | What must be reserved before a restart? | Guaranteed progress changes the exact sequence budget. A fixed list matches an adaptive scheduler under the model. |
| [22 · signed approvals](22-signed-approvals/main.pdf) | Do verified receipts establish an approval quota? | The answer can depend on which clocks share a correction, even with the same signed receipts. |
| [23 · encrypted ranges](23-encrypted-ranges/main.pdf) | How much extra input must a reader authenticate? | Endpoint counts suffice for workload pricing. A separate bound covers every aligned range. |
| [24 · archive proofs](24-archive-proofs/main.pdf) | Where should a verifier keep 64 hashes? | Unequal blocks reduce the worst batch cost but can raise the cost of single records and contiguous windows. |
| [25 · restart contracts](25-restart-contracts/main.pdf) | When do labeled reports change the reservation? | A shared completion guarantee across waves gives timely identities value. Late reports erode the advantage. |
| [26 · range contracts](26-range-contracts/main.pdf) | How should a layout account for demand drift? | The universal switch to equal widths depends on which requests are possible. Caching can reverse an uncached choice. |
| [27 · proof contracts](27-proof-contracts/main.pdf) | Can one cache satisfy every batch-size promise? | Independent optimizations can substantially understate the joint storage requirement. The solver prices both a larger cache and a relaxed bandwidth limit. |
| [28 · layout rank](28-layout-rank/main.pdf) | What must be retained to change a layout later? | One fewer measurement is required to choose an optimum than to report every price. One more scalar extends the price report across chunk counts. |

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
