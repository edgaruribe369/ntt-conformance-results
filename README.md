# Post-quantum cryptography and model deployment

[Edgar Uribe](https://github.com/edgaruribe369) · [All 88 PDFs and citations](papers/) · [Release announcement](papers/ANNOUNCEMENT.md) · [All citations](research.bib) · [Study archive](studies/)

## Quantum key storage

[The Cost of Unknown Refills in Parallel Quantum Key Stores](gap-reserve/Gap-Reserve.pdf) · With four of five sources active and three refills, a modeled reserve of 1.25 batches suffices at equal rates. Weighting the sources by published optical rates raises the minimum to 1.259322 batches without advance notice. [Run the offline tests](gap-reserve/) · [Cite the paper](papers/cite/Gap-Reserve.bib)

## ML-DSA root rotation

[The Byte Cost of Rotating TUF Roots to ML-DSA](root-rotation/Root-Rotation.pdf) · A signed 3-of-5 ML-DSA-65 migration reduced peak file size by 642 bytes while adding 17,234 bytes to the chain. A backward algorithm minimizes the total under a per-file limit when key growth covers a classical signature entry. [Run the offline tests](root-rotation/) · [Cite the paper](papers/cite/Root-Rotation.bib)

## Hybrid TLS over QUIC

[Choosing Hybrid TLS Key Shares Under QUIC Retry](flight-audit/Flight-Audit.pdf) · A sweep of 1,596 OpenSSL configurations found a boundary at 4,390 ClientHello bytes. This size took four datagrams before Retry and five on repeat. Under the measured cost table, tailoring hybrid offers to size saves at most 300 client bytes on average over the best common policy. [Run the offline tests](flight-audit/) · [Cite the paper](papers/cite/Flight-Audit.bib)

## Mathematics working papers

**[28 · How Many Counters Choose an Encrypted Storage Layout?](math-notes-review/28-layout-rank/main.pdf)** · [Code and evidence](math-notes-review/28-layout-rank/) · [Prior work](math-notes-review/28-layout-rank/PRIOR-WORK.md)

For a 128-page model, 1,799 linear measurements select a cheapest layout for any prescribed count from 10 through 113. The optimized 16-chunk layout saved 43.97% of encrypted input on two training groups and 0.73% on held-out queries.

**[27 · Can One Cache Meet Every Proof Budget?](math-notes-review/27-proof-contracts/main.pdf)** · [Code and evidence](math-notes-review/27-proof-contracts/) · [Prior work](math-notes-review/27-proof-contracts/PRIOR-WORK.md)

On a 441-entry manifest, six proof limits each attainable with 64 cached digests require 139 when combined. Meeting every individually optimized batch limit requires 145. A local signature fixture checks 2,205 batches.

**[26 · When Should Encrypted Storage Use Equal Chunks?](math-notes-review/26-range-contracts/main.pdf)** · [Code and evidence](math-notes-review/26-range-contracts/) · [Prior work](math-notes-review/26-range-contracts/PRIOR-WORK.md)

Three sharp thresholds describe when equal chunks become optimal under uncertain demand. In 10,368 encrypted SQLite executions, retaining just the last chunk matched full query caching and reversed one layout ranking.

**[25 · When Does Restart Feedback Save Nonces?](math-notes-review/25-restart-contracts/main.pdf)** · [Code and evidence](math-notes-review/25-restart-contracts/) · [Prior work](math-notes-review/25-restart-contracts/PRIOR-WORK.md)

With at least one lane able to complete both waves, timely labeled reports cut a 16-lane reservation from 16,384 to 4,096 positions. Reporting only the number of successes loses this gain. A local SQLite trial exercises 820 workers.

**[24 · Where Should a Verifier Cache Archive Hashes?](math-notes-review/24-archive-proofs/main.pdf)** · [Code and evidence](math-notes-review/24-archive-proofs/) · [Prior work](math-notes-review/24-archive-proofs/PRIOR-WORK.md)

On a 441-entry public manifest, moving 64 cached hashes lowers the worst proof for 64 records from 174 to 144 helper hashes. For consecutive windows the maximum instead rises from four to nine.

**[23 · How Much Extra Data Must an Encrypted Range Read Fetch?](math-notes-review/23-encrypted-ranges/main.pdf)** · [Code and evidence](math-notes-review/23-encrypted-ranges/) · [Prior work](math-notes-review/23-encrypted-ranges/PRIOR-WORK.md)

A planner limits the excess input for every aligned read. At 16 chunks the selected layout saved 19.80% of input on repeated demand but cost 14.74% more when popular regions moved. The local lab checked 82,992 encrypted range reads.

**[22 · How Many Approvals Survive Clock Uncertainty?](math-notes-review/22-signed-approvals/main.pdf)** · [Code and evidence](math-notes-review/22-signed-approvals/) · [Prior work](math-notes-review/22-signed-approvals/PRIOR-WORK.md)

Python and Node.js each verified 3,840 synthetic signatures. Of 192 changes, 120 met the quota at nominal times, 45 were guaranteed under a common uncertain offset and four under independent offsets.

**[21 · How Many Nonces Must a Restartable Writer Reserve?](math-notes-review/21-nonce-reservations/main.pdf)** · [Code and evidence](math-notes-review/21-nonce-reservations/) · [Prior work](math-notes-review/21-nonce-reservations/PRIOR-WORK.md)

A fixed reservation plan matches the worst-case guarantee of an adaptive scheduler under the stated exit model. A local SQLite exercise checks 300 workers and 31,496 authenticated round trips.

**[20 · Can a Missing Interoperability Report Be Recovered?](math-notes-review/20-interop-matrices/main.pdf)** · [Code and evidence](math-notes-review/20-interop-matrices/) · [Prior work](math-notes-review/20-interop-matrices/PRIOR-WORK.md)

A design with 28 counters recovers a five-by-five table after any three losses. When a whole batch disappears, regrouping raises the guaranteed test count per route from 13 to 243. The local lab checks 1,600 authenticated reads across five interfaces.

**[19 · When Should a Restore Drill Revisit the Same Records?](math-notes-review/19-repeat-audits/main.pdf)** · [Diagnostic, schedule generator and observations](math-notes-review/19-repeat-audits/) · [Prior work](math-notes-review/19-repeat-audits/PRIOR-WORK.md)

In an 80-record model, 157 of 192 possible archive-count summaries allow opposite schedule rankings. Keeping one extra bit about whether any failure persisted settles each comparison. The paper tests the implementation in 20,032 local drills with synthetic encrypted records.

**[18 · When Is a Delayed Count Enough?](math-notes-review/18-delayed-counts/main.pdf)** · [Code, proofs and three service runs](math-notes-review/18-delayed-counts/) · [Prior work](math-notes-review/18-delayed-counts/PRIOR-WORK.md)

Two quota policies with the same state count need different binary counter widths. A three-worker experiment on one host shows when delayed reports still permit an exact decision. In the follow-up run, 94 of 240 cohorts reached a decision on an earlier packet.

**[Companion to Paper 17 · What Does a Recovery Total Tell Us?](math-notes-review/17-finite-telemetry/live/main.pdf)** · [Two local service runs, code and proofs](math-notes-review/17-finite-telemetry/live/)

Two cohorts each returned 791 of 800 records within the same time window. Only one passed every class quota. The companion gives exact bounds on the extra information required to decide and tests five methods on 24,000 synthetic encrypted records.

**[Information sufficiency under resource constraints](math-notes-review/RESEARCH-PROGRAM.md)** · [Paper 17 · How Many States Does a Recovery Test Need?](math-notes-review/17-finite-telemetry/main.pdf) · [Tests and data](math-notes-review/17-finite-telemetry/)

The research program connects matrix theory, number theory, encrypted storage availability and defensive testing. Paper 17 derives the minimum state needed to combine and retract partial counts for class quotas and shows which information survives a passing decision.

**[Publication priorities and three addenda](math-notes-review/PUBLICATION-PLAN.md)** · [16 · Standby service](math-notes-review/16-recovery-capacity/main.pdf) · [15 · Recovery timers](math-notes-review/15-joint-telemetry/main.pdf) · [Reproduce both studies](math-notes-review/verify-recovery.py)

Start with Paper 13 for encrypted storage infrastructure, Paper 12 for the linear algebra of monitoring, and the combined 10–11 study for checkpoint scheduling. Papers 15 and 16 connect these questions to deadline evidence and capacity purchases. Both include local measurements with synthetic inputs.

**[Adaptive Checkpointing Under Write Budgets](math-notes-review/10-11-checkpoint-recovery/main.pdf)** · [Quorum telemetry](math-notes-review/12-quorum-risk/main.pdf) · [Encryption key retirement](math-notes-review/13-key-retirement/main.pdf)

The combined paper and two revisions examine storage recovery, approval availability and maintenance capacity. [Reproduce the studies](math-notes-review/verify-revisions.py) or see the [mathematics collection](math-notes-review/) for the prior-work comparisons, data and original checkpoint drafts.

**[28 numbered papers, a synthesis and a companion](math-notes-review/)** · [The Cost of Retiring Encryption Keys on Time](math-notes-review/13-key-retirement/main.pdf) · [What Does a Clean Restore Drill Certify?](math-notes-review/14-restore-audits/main.pdf)

Paper 13 calculates how much maintenance an encrypted archive needs to retire keys on schedule despite service outages. Paper 14 asks how often a restore drill can report success when at least a specified number of backups would fail. See the [literature comparison](math-notes-review/PRIOR-WORK-7.md) and [screening of 222 notes](math-notes-review/screening-7.csv).

[The Critical Write Budget for Checkpoint Recovery](math-notes-review/11-critical-checkpoints/main.pdf) · [How Much Failure Telemetry Does a Quorum Need?](math-notes-review/12-quorum-risk/main.pdf)

Paper 11 resolves a question from Paper 10 about when a larger write quota stops reducing recovery time. Paper 12 asks which failure counts help operators decide how many replicas to use. See the [literature comparison](math-notes-review/PRIOR-WORK-6.md) and [screening of 222 notes](math-notes-review/screening-6.csv).

[Exact Decisions from Partially Read Attention Blocks](math-notes-review/09-certified-attention/main.pdf) · [Checkpointing Under Deadlines and Write Budgets](math-notes-review/10-replay-budgets/main.pdf)

The papers inspired by Notes 140 and 162 ask when a classifier can decide without reading every attention score and how often a job should save its state when failed writes also count against a budget. See the [literature comparison](math-notes-review/PRIOR-WORK-5.md) and [screening of 222 notes](math-notes-review/screening-5.csv).

[The Exact Cost of Reading a Finite Majority](math-notes-review/07-sequential-majority/main.pdf) · [Robust Angle Design for Cascaded Polarizers](math-notes-review/08-polarizer-stacks/main.pdf)

The papers inspired by Notes 151 and 191 ask when a partial vote can stand in for a full majority and how to align a stack of polarizers when the mounting errors may be correlated. See the [literature comparison](math-notes-review/PRIOR-WORK-4.md) and [screening of 222 notes](math-notes-review/screening-4.csv).

[Ambiguity in Cyclic Records with a Minimum Transition Spacing](math-notes-review/05-cyclic-records/main.pdf) · [Optimal Random Tests for a Paired Hyperplane Cover](math-notes-review/06-private-witnesses/main.pdf)

The studies of Notes 181 and 218 ask how many extra bits distinguish cyclic records and how to choose random tests that reveal individual detector failures by a deadline. See the [literature comparison](math-notes-review/PRIOR-WORK-3.md) and [screening of 222 notes](math-notes-review/screening-3.csv).

[Noise and Storage Limits for Balanced Two-Read Measurements](math-notes-review/03-balanced-readouts/main.pdf) · [Shared Noise and the Cost of Random Parity Simulation](math-notes-review/04-shared-noise/main.pdf)

The new studies ask how much noise remains after paired readouts cancel a common offset and how shared noise changes a digital test. They extend Notes 206 and 208. The [literature comparison](math-notes-review/PRIOR-WORK-2.md) identifies earlier results and explains the scope of each model.

[Optimal Bernoulli Schedules for the Boolean OR Function](math-notes-review/01-singleton-schedules/main.pdf) · [Averaging Copy Penalties in Quantum Entropy Inequalities](math-notes-review/02-entropy-symmetry/main.pdf)

Two studies extend Notes 209 and 220 from Anthropic’s original collection. The first tests how packet loss and transmission order affect the time to a single clear reply. The second studies how uncertainty in 122 marginal entropies affects a quantum entropy inequality. Both use calculated examples. See the [literature comparison](math-notes-review/PRIOR-WORK.md) for the assumptions behind the results and their relation to earlier work.

## Cryptography and discrete mathematics

**[7 working papers](crypto-notes-review/)** · [Where to Restrict Edge Weights on a Cycle](crypto-notes-review/07-cycle-lists/main.pdf) · [What Finite Checks Establish in a Collection of 222 Research Notes](crypto-notes-review/06-evidence/main.pdf)

The series combines a review of [222 research notes](crypto-notes-review/note-index.csv) with independent calculations and offline tests. Two graph papers study the difference between finding a valid assignment and counting how many exist. The other five cover transport, signature formats, one-use reservations, caching and payment rights. The companion laboratory records 52 earlier tests. The papers identify additional experiments separately.

## Renewal timing under repeated checks

- [When Renewal Targets Are Redrawn](renewal-polling/Renewal-Polling.pdf) · One reset of stored renewal times can produce the worst expected batch even when multiple resets are allowed. The paper gives optimal calendars and tests timing routines from Certbot and Boulder offline. [Tests](renewal-polling/) · [Cite](papers/cite/Renewal-Polling.bib)

## Certificate renewal and service scheduling

- [The Cost of Moving One Renewal Window](renewal-recourse/Renewal-Recourse.pdf) · In a model with two groups of 100 certificates, changing one renewal window forces 101 reservations to move at zero slack. With slack equal to 25% of a window, the minimum expected count falls to 43.19. [Tests](renewal-recourse/) · [Cite](papers/cite/Renewal-Recourse.bib)
- [Which Events Must Agree?](calendar-inspection/Calendar-Inspection.pdf) · One check ruled out each of 114 selected overestimates. Alternative schedules kept 40 peaks too high. Five checks per claim recovered all 580 modeled peaks. [Tests](calendar-inspection/) · [Cite](papers/cite/Calendar-Inspection.bib)

## Adaptive timing audits in quantum networks

[How Much Link Time Can an Audit Recover?](notification-time/Notification-Time.pdf) · For 8,999 binary status changes, the first 35 reads in four batches can guarantee resolution of only 1/900 of the timeline. The paper also bounds a two-batch policy using published summaries of 15,000 quantum network requests. [Run the offline tests](notification-time/) · [Cite the paper](papers/cite/Notification-Time.bib)

## Joint service limits in quantum networks

- [When Disruption Limits Interact](disruption-windows/Disruption-Windows.pdf) · A sharp bound on checking selected event positions and a study of 732 modeled cases. A simple elapsed-time check recovers all six changed railway reserve decisions. [Tests](disruption-windows/) · [Cite](papers/cite/Disruption-Windows.bib)

## New editions in quantum networking

- [When Should a Quantum Link Recheck Access?](quantum-authorization/extension/Quantum-Authorization-v2.pdf) · One pause after 20 ms of silence cut modeled approval queries by 17.52% with at most 250 μs of added wait per request. Removing 13 long requests lowered the saving to 8.43%. [Tests](quantum-authorization/extension/) · [Cite](papers/cite/Quantum-Authorization-v2.bib)
- [When Can a Key Relay Change Routes?](relay-handoff/extension/Relay-Handoff-v2.pdf) · A modeled railway key store supports every three handoffs under a three-hour rest rule yet fails on a fourth. A linear scan finds the required storage across repeated transitions. [Tests](relay-handoff/extension/) · [Cite](papers/cite/Relay-Handoff-v2.bib)
- [Scheduling Fresh TLS Authentication](refresh-capacity/extension/Refresh-Capacity-v2.pdf) · In two replays using local post-quantum TLS byte counts, seven and four possible ticket declines erase the guaranteed peak rate advantage. A spacing rule changes the result. [Tests](refresh-capacity/extension/) · [Cite](papers/cite/Refresh-Capacity-v2.bib)

## Quantum networking research series

[Research guide and ranked findings](quantum-research/) · Twelve working papers with proofs, benchmarks and internal cross-checks. [All paper citations](papers/)

## Quantum network security and service planning

[Industry guide](quantum-services/) · Cisco, Qunnect, Harvard, AWS and Delft experiments, plus open questions for controllers and key managers.

- [Forecast Precision in Quantum Key Networks](quantum-forecast/Quantum-Forecast.pdf) · A single understated positive target at an unknown slot can erase the controller’s guaranteed storage savings. The study checks 157 capacity levels on railway rates with modeled requests. [Tests](quantum-forecast/) · [Cite](papers/cite/Quantum-Forecast.bib)

## Demand uncertainty in quantum networks

- [What Can Key Meters Tell Us About Demand?](demand-uncertainty/Demand-Uncertainty.pdf) · A Cambridge key store fell by 201 keys. Using the same conditional withdrawal totals every 64 intervals, the worst reserve is 232 keys with fixed receipts and 202 when refills follow demand with the reconstructed delays. [Full proofs and tests](demand-uncertainty/) · [Cite](papers/cite/Demand-Uncertainty.bib)
- [How far ahead must a planner see?](quantum-continuity/) · In a T12 planning experiment, widening the independently eligible share of modeled requests from 1% to 10% reduced perfect preview from 3,390 to 150 seconds at fixed capacity. Includes proofs, tests and two further industry questions.

## Quantum key supply, signing and certificate replacement

- [How Much Key Material Must a Link Hold?](quantum-transition/Quantum-Reserve.pdf) · **v2** · The adaptive reporting algorithm matched all 372 minimum costs across seven inputs. On a one-day Cambridge record, exactly 186 of 1,147 blocks needed detail to certify the observed 201-key decline under the reporting model. [Pilot studies](quantum-transition/prospects/PROSPECTS.md) · [Reproduce](quantum-transition/) · [Cite](papers/cite/Quantum-Reserve.bib)
- [When Can Classical Signing Stop?](trust-retirement/Signing-Retirement.pdf) · For five distinct approvers with at least three post-quantum signatures, ending classical signing raises the minimum raw signature payload from 10,055 to 16,545 bytes in the example. Includes 155,812 policy checks and a local Ed25519 and ML-DSA-65 replay. [Reproduce](trust-retirement/) · [Cite](papers/cite/Signing-Retirement.bib)
- [How Late Can a Certificate Warning Arrive?](certificate-capacity/Replacement-Deadlines.pdf) · A formula gives the last feasible time to identify a team with a shortened installation window. At 2,400 certificates per minute, the modeled plan succeeds at hour 64 and fails at 65. A public incident motivates the workload scale. [Reproduce](certificate-capacity/) · [Cite](papers/cite/Replacement-Deadlines.bib)

## [Certificate trust and incident response](trust-history/)

[Where Release Timestamps Matter for TLS Trust Bundles](release-clocks/Release-Clocks.pdf) · Across 694 days, Certifi and pip differed by 2,165.64 certificate-days on the source timeline and 4,392–4,519 under a release-date model. A separate Node.js replay shows which missing timestamps to recover together. [Run the offline tests](release-clocks/) · [Cite the paper](papers/cite/Release-Clocks.bib)

[What Trust Store Snapshots Miss](trust-history/Trust-History.pdf) · Quarterly reports missed 84 of 403 completed disagreements lasting at least 30 days in historical source files from Certifi, Node.js and pip. An event-driven selector witnessed all 403 with 32 stored snapshots. This measures source history. It cannot establish runtime exposure. [Run the offline tool](trust-history/) · [Cite the paper](papers/cite/Trust-History.bib)

## [Applied cryptography and encrypted record lengths](inference-lab/)

- [TLS Padding Beyond a Fixed Catalog](inference-lab/record-sizing/Record-Sizing.pdf) · A 40% ceiling for every framed size from 446 through 16,384 bytes. The optimal randomized rule cuts peak expected overhead from 38.71% to 31.05% compared with the best single unit. [Proof and TLS replays](inference-lab/record-sizing/)
- [Hiding Object Order in TLS Record Streams](inference-lab/record-order/Record-Order.pdf) · An exact framing rule to hide retrieval order for a known multiset. On 113 public certificates a session choice reduced worst expected overhead from 35.97% to 25.09% with a 40% ceiling on each outcome.
- [Pooling Signed Replies Before TLS Fragmentation](inference-lab/pooled-replies/Pooled-Replies.pdf) · An optimal distribution for pooled two-size replies. In a signed certificate replay, packing alone explained all savings in one grouping. Changing the rule saved an additional 14.30 bytes per triple in an exploratory second grouping.
- [Padding TLS Records Under Distribution Shift](inference-lab/tls-padding/TLS-Padding.pdf) · A sharp bound for TLS record-length privacy under shifting traffic. With two extra reference bits per pair, the ten-group test with ML-DSA-65 and Ed25519 saved 2.40% of record bytes over the smaller-budget rule.

[Signed object replay](inference-lab/record-order/) · [Pooling tests](inference-lab/pooled-replies/) · [Advisory review](inference-lab/tls-padding/ADVISORIES.md) · [Cite the studies](inference-lab/CITATION.md)

## [Exact decisions and metadata privacy in model systems](inference-lab/)

- [Private Early Exits Across Many Groups](inference-lab/multigroup-routing/Many-Groups.pdf) · A ten-family router and optimal two- and three-request rules at fixed total samples. The matched-budget three-request replay saved 8.83% of conditional evaluations.
- [When Can a Router Reuse Its References?](inference-lab/reference-reuse/Reference-Reuse.pdf) · Why a fixed reference table can fail on its second use. A joint three-request rule gives a strict expected improvement in a binary model. The primary trained-router replay saved 0.11% of conditional evaluations.
- [Private Counts for Early-Exit Routers](inference-lab/count-privacy/Count-Privacy.pdf) · The least extra work to equalize visible counts for one request and a sharp bound on what separate thresholds miss for two. The base replay added 612 evaluations to 11,708.
- [Two Rounds to Route a Request](inference-lab/two-round/Two-Rounds.pdf) · An exact two-round query law for hierarchical routing and tests on three trained intent classifiers. A separate margin guard gave the CPU speedup.
- [The Price of Causal Padding](inference-lab/causal-padding/Causal-Padding.pdf) · Optimal bandwidth and ordering under a length-only observer with one active slot and a dominant response increment. The test covers 3,715 authenticated frame round trips.
- [When One Tool Check Supports Both Answers](inference-lab/shared-checks/Shared-Checks.pdf) · When can a fixed set of weighted checklists be decided without evaluating every shared tool result? The document-routing experiment saved two calls over cancellation.
- [Private Precision Menus](inference-lab/precision-menus/Private-Menus.pdf) · The expected cost of keeping an adapter choice private while retaining a best precision method at every empirical tolerance.

[Cite these papers](inference-lab/CITATION.md) · [Download the research kit](https://github.com/edgaruribe369/ntt-conformance-results/archive/refs/heads/main.zip) · [Compare prior work](inference-lab/PRIOR-ART.md)

## [Information and privacy across public disclosures](public-disclosure/)

[The Price of One More Hash](public-disclosure/merkle-lesson/Proof-Choices.pdf) is a guided lesson on Merkle proofs. In a fixed-order example with 128 requests, allowing one extra digest cuts the number of required layouts from 128 to 16. [Reproduce all 2,048 checks](public-disclosure/merkle-lesson/)

Three working papers by Edgar Uribe cover sequential disclosure, Hamming-code layouts and statistical simulation. The package contains full proofs, LaTeX sources, 16 reproducible experiments and five additional tests.

- [Privacy Across Two Disclosures](public-disclosure/Two-Disclosures.pdf) holds the behavior of each visit fixed. Coordinating the two visits reduced joint feature information by 20.9% in a handwritten-digit experiment.
- [The Cost of a Public Layout](public-disclosure/Public-Layouts.pdf) proves a sharp threshold of 24 templates near the seven-bit perfect-code endpoint.
- [What the Proof Leaves Public](public-disclosure/Proof-and-Metadata.pdf) classifies when a single simulator is optimal at every fixed horizon and compares two binary record formats.

[Cite the three papers](public-disclosure/CITATION.md) · [Download the research kit](https://github.com/edgaruribe369/ntt-conformance-results/raw/refs/heads/main/public-disclosure/Privacy-Research-Kit.zip) · [Read the literature review](public-disclosure/PRIOR-ART.md)

## [Signed Agreement Profiles for Language Model Releases](release-lab/paper/Signed-Agreement-Profiles.pdf)

A model update can change fewer tokens overall and still miss a customer's agreement target on more texts. On four of five Qwen4 adapters, the preferred bf16 method depended on the threshold. Explore the 18 smaller pairs and the five larger-model evaluations separately.

[Read the consolidated study](release-lab/) · [Download the offline pilot and explorer](https://github.com/edgaruribe369/ntt-conformance-results/raw/refs/heads/main/release-lab/release-pilot.zip) · [Test your own export](release-lab/PILOT.md) · [Encrypted loading benchmarks](release-lab/session/)

**Background** · [When Fewer Routing Changes Fail a Model Release](trained-router/paper/Model-Release-Gates.pdf) · [Quantizing Expert Score Differences on a Shared Grid](trained-router/paper/Contrast-Rounding.pdf) · [Initial 13-pair pilot](https://github.com/edgaruribe369/ntt-conformance-results/tree/7e8601a3387f2e9d306847205daad5280dcb183e/trained-router/per-example)

**Earlier work** · [How Many Bits Preserve the Experts?](private-router/paper/Private-Routers.pdf) · [Expert vote stability](private-router/quality/) · [Signed model components](private-router/bundle/)

## [Which Paired Counts Must a Release Keep?](release-lab/decision-counts/Paired-Counts.pdf)

How much pairing information does a team need to preserve its release rules? This mathematical companion connects model updates, two-hop TLS and retry histories. With both marginal histograms known, just 16 additional counts settled a 99% zero-new-failures rule across 23 adapter comparisons. Preserving every transition table took 101.

[Read the proofs and results](release-lab/decision-counts/) · [Download 33 offline tests](https://github.com/edgaruribe369/ntt-conformance-results/raw/refs/heads/main/release-lab/decision-counts/convergence-kit.zip) · [Faster multi-record loading](release-lab/activation/)

## [When Threshold Optima Cannot Coexist](continuity-bounds/paper/Threshold-Optima.pdf)

How much can a report overstate when it combines the best result for each threshold? A sharp harmonic bound and 28 fits to German electricity data illustrate the gap between separate and simultaneous optima. [Tests and certificates](continuity-bounds/)

## Projects

| Research area | Start here | Paper or results | Reproduce |
| --- | --- | --- | --- |
| Routing, verification and privacy | [Inference lab](inference-lab/) | [Working papers](inference-lab/CITATION.md) | [Test suite](inference-lab/verify.py) |
| Information theory and privacy | [Public disclosures](public-disclosure/) | [Three papers](public-disclosure/CITATION.md) | [Experiments](public-disclosure/atlas/) |
| Signed release checks | [Model release lab](release-lab/) | [Consolidated paper](release-lab/paper/Signed-Agreement-Profiles.pdf) | [Benchmark](release-lab/benchmark.py) · [All cohorts](release-lab/analysis.json) |
| Model release quality | [Prediction gate](trained-router/gate-cli/) | [Release paper](trained-router/paper/Model-Release-Gates.pdf) | [111 comparisons](trained-router/gate-replay.json) · [Adapter analysis](trained-router/fair-report/) |
| Trained expert routers | [Rounding experiment](trained-router/) | [Quantization paper](trained-router/paper/Contrast-Rounding.pdf) | [Follow-up results](trained-router/contrast.json) · [Checks](trained-router/contrast-review/) |
| LLMs and cryptography | [Encrypted expert routers](private-router/) | [Working paper](private-router/paper/Private-Routers.pdf) | [Loader](private-router/deployment.py) · [All tests](private-router/reproduce.py) |
| TLS migration | [PQ migration audit](pq-migration-audit/) | [TLS white paper](studies/2026-12-22/TLS-Connection-Evidence.pdf) | [Examples](pq-migration-audit/examples/) · [AWS importer](pq-migration-audit/alb/) |
| Digital signatures | [ML-DSA verification scheduling](mldsa-verification/) | [Paired timings](mldsa-verification/summary.csv) | [OpenSSL benchmark](mldsa-verification/bench.c) · [Math checks](mldsa-verification/check_schedule.py) |
| Software testing | [Release report quality](test-report-quality/) | [White paper](studies/2026-12-22/Test-Report-Evidence.pdf) | [Test cases](studies/2026-12-22/retry-study/) |
| ML-KEM and ML-DSA | [NTT transform conformance](ntt-transforms/) | [Original timing study](ntt-transforms/#where-the-time-went) | [Comparison design](ntt-transforms/#why-the-baseline-matters) |

These are independent working papers and local experiments. The original router study used synthetic weights. The follow-ups use small trained character models and separately analyze published adapter results. The TLS study uses controlled connections. The timing studies describe one machine. Each project states its own limits and licensing terms.

## Related work on model weights

- [Weight Lab](https://github.com/edgaruribe369/weight-lab) collects papers about quantization, expert routing and low-rank updates.
- [Rounded Away](https://github.com/edgaruribe369/rounded-away) studies how much information survives rounding.
- [Fair Merge](https://github.com/edgaruribe369/fair-merge) studies precision loss when merging adapters.
- [Birthday Test](https://github.com/edgaruribe369/birthday-test) studies the history of quantized weights.

## Original transform study

The [NTT project](ntt-transforms/) retains the original measurements and citation. Earlier white papers and fixtures remain at their [dated paths](studies/2026-12-22/). Use [research.bib](research.bib) to cite an individual paper or experiment.
