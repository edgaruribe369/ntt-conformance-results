# When can a quantum controller stop refreshing permissions?

**[Read the full revised paper](Quantum-Authorization-v2.pdf)** · [Source and references](paper/main.tex) · [BibTeX](../../papers/cite/Quantum-Authorization-v2.bib) · [RIS](../../papers/cite/Quantum-Authorization-v2.ris)

Edgar Uribe · 23 December 2026 · Second edition of [When Should a Quantum Link Recheck Access?](../Quantum-Authorization.pdf)

**One short pause can replace thousands of unused decisions across a workload.** In an offline replay of 10,500 Delft requests, a controller that suspends renewal once after 20 ms of silence uses 69,537 policy queries instead of 84,304. It still requires a timely approval at every command dispatch and at a hypothetical application release. No single request pays more than one 250 μs delay. Removing thirteen long requests reduces the saving from 17.52% to 8.43%.

The operational question is whether the controller can **hold the next action** while waiting for a fresh answer. The result is a conditional guarantee for a classical control model. Delft recorded timestamps, not these actions, authorizations or latency changes.

## 1. Two different commitments

[Cisco's controller architecture](https://outshift.cisco.com/blog/quantum/cisco-quantum-network-controller) describes retries, reinitialization and coordination of resources with finite lifetimes. What should an operator promise if a policy changes while an operation is outstanding?

The [parent paper](../paper/main.tex) measures how long a previously admitted command may remain unresolved. That clock can extend well beyond a policy deadline. Here a separate gate must approve each new dispatch and each release to an application. The physical outcome can still arrive late. A release gate is useful only if the operator controls the final handoff and the application has not already obtained the resource or result. It cannot reverse a measurement or revoke a state already delivered. Neither study evaluates a vendor implementation.

### Model

Time is continuous. Our replay uses exact integer microseconds. Within one request let $0 < e_1 < \dots < e_m = T$ be the nominal readiness times for dispatches and the final release, relative to request creation. A hold of $w_i$ shifts **all subsequent events** by that amount. Event $i$ therefore becomes ready at $t_i=e_i+\sum_{j<i} w_j$ and acts at $t_i+w_i$. The model preserves inter-event processing times. It does not assume that a real slot-based controller can preserve these times after a delay.

One serial worker begins a mandatory policy query at zero. Each query started at $s$ takes $d$ time, and its view of policy can already be $b$ old at issue. For a maximum policy age $A$, put $u=A-b$ and assume $u\ge 2d>0$, $e_1\ge d$. We model a fixed delay, also the conservative case where an earlier result is buffered until a known deadline. A successful query is eligible on $[s+d,s+u]$. At any permitted action, policy age is at most $(s+u)-(s-b)=A$. A continuously effective revocation older than $A$ must therefore be reflected if the assumed staleness bound holds. This does not imply immediate revocation or causal consistency.

All workload calculations assume unchanged affirmative decisions scoped to the same request and allowed action types. A denial, policy invalidation, timeout, expired resource or scope change must block use and trigger the corresponding service policy. An operation requiring a fresh decision specific to its outcome cannot share these approvals. We permit no action with an expired approval.

A controller observes readiness without forewarning. While a request remains open and no event is pending, another event could become ready at any later real time, subject to the first-event lead above. A gate uses the first eligible approval, including one already available. Readiness and completion take precedence over a tied renewal. Count every launched query, even a query that finishes after closure. The workload assumes sufficient inter-request idle time to finish such a query.

## 2. A threshold at one policy round trip

Suppose each event may wait at most $h$, and write $p=u-d$. A policy needs to meet this bound on *all* admissible continuations. The following results apply to one request and therefore add across serialized requests.

### Proposition 1. Count with hindsight and on demand

The minimum possible count $N_*$ is obtained by covering gates through $u$ with the first approval and repeatedly covering an interval of length $p$ beginning at the next uncovered nominal gate. This count is attainable without foresight when $h=d$.

**Proof.** Assign each action to the most recent available valid approval. Its index never decreases, so actions form consecutive groups, possibly with unused approvals. The first check reaches no later than nominal time $u$. All other groups have nominal span at most $p$, since holds only increase elapsed time between actions. The longest admissible prefix can replace any shorter first group, absorbing entire groups and trimming one later group without violating the span bound. Iteration proves the lower bound, allowing an empty first group. A planner knowing the gates can issue the next query $d$ before each new group's first nominal gate. The previous expiry precedes that gate, and $u\ge 2d$ prevents worker overlap. This attains the bound without holds.

Without foresight, whenever an event arrives with no eligible approval, start a new query then and wait $d$. The resulting approval lasts $p$ beyond the action. All later readiness times shift by the same $d$ until the next hold, so the group ends at exactly the same nominal boundary as in the greedy cover. Total added wait is $d(N_*-1)$. $\square$

### Proposition 2. An arbitrarily small reduction in tolerated hold can be costly

For $0\le h<d$, put $P=p+h$. Any causal controller satisfying the stated requirements launches at least

$$
\max\{N_*,\lceil T/P\rceil\}
\ \ge\ \max\{N_*,\lfloor T/u\rfloor+1\}
$$

queries. Launching every $P$ while the request is open is feasible and uses at most $\lceil T/p\rceil$ queries. At $h=0$ this is exact.

**Proof.** Suppose the last issue was at $s$ and the request remains open past $s+P$. If there is no renewal by that time, consider a continuation with no further readiness until just after $s+u$. No gate is waiting at $s+P$ because $s+d\le s+P\le s+u$ and covered gates act immediately. A gate ready at $s+u+\epsilon$ must have its new query underway by $s+P+\epsilon$, strictly before readiness. On the continuation with no signal the next issue must therefore occur by $s+P$, by taking arbitrarily small positive $\epsilon$. Causality makes the same deadline necessary on the original history. Induction gives the ceiling bound since completion cannot precede $T$. The strict inequality $P<u$ gives the second bound.

Under periodic issuance, gaps between successive eligible windows have length $h$, so every event can act within its budget. Each such gap can hold at most one event because later readiness follows its execution. With $N$ launches, completion is at most $T+(N-1)h$ and strictly after the last launch at $(N-1)P$. Thus $(N-1)p<T$, giving the upper bound. $\square$

Continuous uncertainty matters. If readiness is guaranteed to occur on a known discrete grid, the earliest time strictly after expiry can be later. Advance notice, a device-specific minimum remaining duration or an authoritative invalidation channel can also change this argument. The bound is for an arbitrary-interval service promise, even when evaluated on a quantized record.

## 3. A controller with a hard total hold limit

Repeated demand checks can add many round trips to a request. To bound the **entire** added wait by $d$, start with continuous coverage, renewing every $p$. At the first renewal time at least $Q$ after the most recent executed gate (or creation if none), suspend renewal. Use any still-valid approval. At the first uncovered readiness, require a new check, wait for its result, and resume continuous coverage for the rest of the request. Never suspend a second time. Only the renewal traffic pauses. The authorization requirement remains in force.

**Proposition 3.** For every $Q\ge0$, the rule adds at most $d$ to total request time and never requires more queries than continuous coverage.

**Proof.** Before suspension and after restart, approval windows touch. Thus at most the first uncovered gate waits. With no suspension or no uncovered gate the count bound is immediate. Otherwise suppose the first skipped renewal is at $kp$ after $k$ launches. The last approval expires at $kp+d$. Let $t$ be the first uncovered readiness, so $t>kp+d$. There was no earlier hold and completion is now $T+d$. Counting the launch at $t$ gives

$$
k+\left\lceil\frac{T+d-t}{p}\right\rceil
\le k+\left\lceil\frac{T-kp}{p}\right\rceil
=\lceil T/p\rceil .
$$

This also proves that trying each skipped renewal $kp<T$, finding the first gate after $kp+d$, and including the no-suspension option gives an exact hindsight benchmark within this single-suspension family. If no later gate is uncovered, the count is simply $k$. $\square$

The quiet-time rule is causal. Neither $T$ nor the next readiness time is available to the controller. The implementation uses the next event time only to advance a replay clock through due timer events. It processes each gate and scheduled query once. The separate hindsight benchmark uses binary search per potential suspension.

## 4. Replay and attempted falsification

The [Pompili, Delle Donne et al. public experiment](https://doi.org/10.4121/16912522.v1) supplies 402,553 command starts and 10,500 request OK timestamps. We set a hypothetical release gate at each OK and assume gating can precede any application use. The resulting 413,053 gates belong to 10,500 requests spanning 1,561.82366 seconds of active time. Measured minimum creation-to-first-start time was 300 μs and minimum time between requests was 440 μs. We shift later request creations to preserve original idle times between requests. No observation of application access, policy response, revocation or quantum memory lifetime is implied.

The primary scenario sets $A=20$ ms, $b=0$ and $d=250$ μs to match a sensitivity case in the parent study. The [experiment paper](https://doi.org/10.1038/s41534-022-00631-2) describes a 20 ms scheduling bin. No source sets these authorization requirements for Delft.

| Policy | Query lower bound | Queries | Delayed gates | Delayed final gates | Total added seconds | 99th percentile added μs per request | Maximum added μs per request |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Continuous, no hold | 84,304 | 84,304 | 0 | 0 | 0 | 0 | 0 |
| Periodic, 125 μs per gate | 83,817 | 83,824 | 3,122 | 56 | 0.196450 | 310 | 3,775 |
| Periodic, 249 μs per gate | 83,327 | 83,364 | 6,446 | 110 | 0.915791 | 1,182 | 16,051 |
| On demand, 250 μs per gate | 55,262 | 55,262 | 44,762 | 1,748 | 11.190500 | 8,250 | 25,000 |
| One suspension, $Q=20$ ms | 60,923 | 69,537 | 1,607 | 116 | 0.401750 | 250 | 250 |

The final row's lower bound applies within the single-suspension family. Percentiles use the nearest rank over all requests. A delayed final gate counts a hold **at** that gate, separate from delay carried forward from an earlier dispatch.

At any hold budget strictly below 250 μs, the summed universal bound is 83,327. At exactly one round trip the demand rule needs 33.68% fewer queries than this bound, but one request accumulates 25 ms of delay. This is a threshold in the model's information and service assumptions. Continuously distributed readiness is not required. Possible readiness at arbitrary instants is.

### Three ways to challenge the result

1. **Remove the tail.** Dropping all thirteen requests longer than ten seconds leaves 70,592 continuous queries versus 64,643 for one suspension at $Q=20$ ms. Only 8.43% of the queries disappear. On individual runs of the original sweep, the reduction ranges from 4.74% to 48.15%. These runs share an apparatus. No confidence interval for another network is implied.
2. **Change the rule.** Suspending at the first renewal opportunity ($Q=0$) costs 79,796 queries and holds 8,886 requests. Waiting for 100 ms of silence saves more queries than waiting 20 ms on the full sweep (68,972 versus 69,537), but costs more on the trimmed sweep (67,545 versus 64,643). We report 20 ms as one transparent, age-sized threshold. Selecting the best threshold on this trace would overstate transferability.
3. **Budget policy propagation.** At $d=250$ μs, changing $b$ from zero to 5 ms shrinks usable lifetime to 15 ms. Continuous workload rises from 84,304 to 111,128, and demand workload from 55,262 to 69,064. The [full grid](results.json) covers three response times and five staleness budgets. Faster signature verification alone cannot establish either end-to-end bound.

The original 61,458-check result concerned command outcome timing with hindsight and instantaneous decisions. Here even a policy with no additional holds can only control **release**, not when a physical operation ends. Comparing those counts as if they offered the same guarantee would be incorrect.

## 5. What breaks when requests arrive on a fixed clock?

The [adjacent-request check](arrivals.json) keeps each request's original creation time and runs its own gates in isolation. On demand, 4,850 of 10,499 transitions would release after the next request had already begun. In 1,173 transitions the policy worker would still be busy. At 249 μs the corresponding counts are 385 and 18. Continuous renewal and the 20 ms quiet rule each produce **zero conflicts of either kind**. This check detects incompatible assumptions. It does not predict queue lengths after contention. For the two conflict-free policies induction over requests establishes that the isolated schedules can be concatenated on this clock.

First determine whether the service has authority to hold both gate types. A tentative release message may already expose a measurement or grant memory access. If so, the model requires an earlier controlled boundary. Then record policy snapshot time, decision arrival, scope, gate readiness, action and hardware slot separately. Count late or canceled actions and expired reservations. A single 250 μs hold can miss a slot by much more than 250 μs in wall time. The total hold theorem covers inserted waits only.

A strong replication would freeze the threshold before collecting a separate workload. Compare against continuous renewal, demand-only checks, push invalidation with its documented consistency semantics, and the operator's existing policy at identical required age. Discard the service model if the worker queues across requests, if denied decisions dominate, or if the next gate cannot absorb a delay. In those cases an explicit queue or a slot simulation must precede a service claim.

### Relationship to prior work

- [Gray and Cheriton, Leases (1989)](https://web.stanford.edu/class/archive/cs/cs240/cs240.1076/readings/89-leases.pdf) established expiring grants for cache consistency. [Pang et al., Zanzibar (2019)](https://www.usenix.org/conference/atc19/presentation/pang) describe causally ordered access decisions. A bound on elapsed time alone cannot provide that semantics.
- [Atre et al., Caching with Delayed Hits (2020)](https://www.microsoft.com/en-us/research/wp-content/uploads/2022/04/2020_delayedhits.pdf) examine how waiting for data affects latency beyond miss counts. This model has one serialized chain, no cache competition, a mandatory initial query and a hard policy age.
- [Cisco's control-plane announcement](https://blogs.cisco.com/news/quantum-networking-gets-a-control-plane), [Pompili et al.](https://doi.org/10.1038/s41534-022-00631-2) and [QNodeOS](https://doi.org/10.1038/s41586-025-08704-w) motivate separating execution, retries and application availability. The work here contributes conditional query bounds and a one-suspension comparison. No priority claim is made for lease renewal or periodic coverage.

## 6. Reproduce and inspect

Run from this extension directory within the repository with Python 3.12, Bash and the standard library. The first test is offline. The second command optionally obtains the original public ZIP. To use an existing copy, omit the download and supply its path to each replay command.

~~~sh
set -eo pipefail
python3 -B test_gates.py | cmp - tests.json
python3 -B ../link_trace.py link.zip --download
python3 -B gates.py link.zip | cmp - results.json
python3 -B arrivals.py link.zip | cmp - arrivals.json
python3 -B rolling.py link.zip | cmp - rolling.json
~~~

[Controller and replay](gates.py) · [Fixed arrivals](arrivals.py) · [Independent checks](test_gates.py) · [Test counts](tests.json) · [Recorded results](results.json) · [Parent trace verification](../link_trace.py) · [Data attribution and transformations](../PROVENANCE.md)

The separate integer simulator checks action eligibility one tick at a time. The suite enumerates small gate sets, every partition at smaller counts and candidates at the first feasible count, and all single-suspension positions. Across 13,985 exhaustive and 750 seeded cases it checks 40,258 hold policies, 64,157 suspension choices and 70,695 quiet-time policies. The continuous adversary argument is a proof, independent of this discrete test.

The source archive is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) by its creators. Derived data use the 30 September 2021 client fidelity sweep, converted to relative times, with hypothetical holds added. The [parent MIT license](../LICENSE) applies only to original software. Cite the second edition when reporting its extended results.

## 7. What if only one release in a hundred can wait?

Sections 19–21 study a separate authorization decision at final release. Dispatch still needs its own approval. One 250 μs delay is allowed per rolling window of 100 releases. A policy that caps proactive queries at 183 when the delay budget is available uses 73,560 queries compared with 84,304 under continuous coverage on the original sweep. Applying the cap unchanged to 4,500 full-state tomography requests reduces 87,437 to 78,524. The reductions fall below 1% on both workloads when requests longer than ten seconds are removed.

[The additional test](rolling.py) verifies the [recorded results](rolling.json) and the two-mode hindsight comparator. The second timing table comes from the same [4TU deposit](https://doi.org/10.4121/16912522.v1), file 20210930_172629_full_state_tomography_client_link_layer_request_timestamps.csv. The calculation uses the difference between creation and OK in integer microseconds, checks each source digest, and preserves request order. It is an exploratory transfer comparison on the same apparatus. No quantum state survival is inferred.

## Build the paper

Run two passes of pdflatex on main.tex in the paper directory with TeX Live, Latin Modern and the AMS packages. The source includes the references. For the first edition's experiments follow the [original instructions](../README.md). All new calculations run locally.
