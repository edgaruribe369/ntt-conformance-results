# When ticket declines erase the guaranteed bandwidth benefit of TLS resumption

**[Read the full revised paper](Refresh-Capacity-v2.pdf)** · [Source and references](paper/main.tex) · [BibTeX](../../papers/cite/Refresh-Capacity-v2.bib) · [RIS](../../papers/cite/Refresh-Capacity-v2.ris)

Edgar Uribe · Second edition · 23 December 2026

[Original study](../Refresh-Capacity.pdf) · [Measured bytes](offer.csv) · [Sweep results](results.json) · [Second clock](second.json) · [Short certificates](saturation.json) · [Tests](test_reserve.py)

**A high ticket acceptance rate by itself cannot guarantee lower peak capacity.** On a clock of 10,500 requests, permitting seven declines at arbitrary positions makes the minimum guaranteed rate exactly the all-full rate. Six leave a strict benefit. On a separate 4,500-request clock from the same apparatus the boundary is four. The thresholds are exact for this model, with no assumptions about how likely those positions are. Both conclusions hold with a directly trusted leaf and with an intermediate certification authority.

These are statements about a hypothetical service commitment. We measured TLS exchanges locally and used public quantum experiment timestamps. We have no measured ticket rejection rate, network throughput or controller logs. The service can still save considerable total traffic when its worst-case rate equals the all-full rate.

## What an operator could check

[TLS 1.3, RFC 9846 §2.2](https://www.rfc-editor.org/rfc/rfc9846.html#section-2.2) permits a full certificate exchange when a ticket offer is declined. [AWS discusses ticket acceptance across hosts behind one endpoint](https://aws.amazon.com/blogs/security/make-post-quantum-cryptography-updates-routine-with-aws-lc/) and the differing costs of key establishment and authentication. A successful connection can incur the full authentication cost even if the client offered a ticket.

An operator with a hard deadline should first measure the number of new eligible connections after pooling. For those connections, record aggregate offered, accepted and declined counts by short time window, together with size and completion quantiles. Keep ticket values and key material out of telemetry. Estimate what the service can promise about declines in its busiest windows. Measure both the all-full and ordinary reuse paths under the same trust policy. A global success fraction hides the location of the more expensive exchanges.

The proof below shows why the location matters. It does not recommend disabling tickets, changing sharing boundaries or allowing a weaker mode when a deadline cannot be met. A separate authentication or authorization requirement takes priority. A rollout should validate this model against new, consented traces, retaining the actual flight order and ticket acceptance constraints.

## Local measurements

[The C harness](offer.c) uses the memory BIO helpers from the parent study. OpenSSL 3.5.10 negotiates TLS 1.3, X25519MLKEM768 and TLS_AES_256_GCM_SHA384. All certificate keys and signatures use ML-DSA-65. No socket, key file or production service is used. The client verifies the leaf, hostname and expected chain length at full authentication. Early data is off. The direct experiment trusts one self-signed leaf. The second generates a root, one intermediate and a server leaf, trusting only the root and sending the intermediate with the leaf.

Each block opens four connections to the same local identity. A fresh exchange on server context A issues a ticket, a resumption on A issues another, a ticket offer to independently initialized B completes with certificate authentication, and the resulting B ticket resumes on B. The harness checks the reuse decision at both ends. Eleven repetitions per profile give **88 connections**. Every row includes one replacement ticket and excludes shutdown, application traffic and lower layers. Each mode had constant directional sizes under this configuration.

| Trust path | Full F | Resumed R | Offer declined H |
| --- | ---: | ---: | ---: |
| Direct leaf | 1,467 + 10,411 = 11,878 | 1,738 + 1,584 = 3,322 | 1,738 + 10,411 = 12,149 |
| Intermediate | 1,467 + 15,897 = 17,364 | 1,738 + 1,584 = 3,322 | 1,738 + 15,897 = 17,635 |

Each cell adds client and server bytes. A decline costs 271 bytes more than a planned full exchange. The model uses this measured branch, which completes within the same connection. A timeout, abort or extra reconnect requires a different model.

## Workload and decisions

We use the [Pompili, Delle Donne et al. deposit](https://doi.org/10.4121/16912522.v1), CC BY 4.0, described in [npj Quantum Information 8, 121 (2022)](https://doi.org/10.1038/s41534-022-00631-2). [Provenance](../PROVENANCE.md) documents the fidelity-versus-rate sweep. [second.py](second.py) checks the archive and both request CSV digests, including the full-state tomography sequence collected later on 30 September 2021. It subtracts the first client creation time from each series and preserves the gaps in microseconds. The two schedules share experimental equipment. Neither contains observed TLS arrivals.

We assign one eligible TLS connection to each release $t_j$ in strict order. The complete release schedule is known before planning. The controller learns whether an offer succeeded only after it chooses the action. All connections have deadline $t_j+D$. The first job is full. Subsequently an offer is permitted only if the release of the last certificate-authenticated job is at most $A$ old at the new release. Both a deliberate full exchange and a declined offer reset that clock. A resumption does not. Tickets for the same service are otherwise assumed available, valid and issued successively. Policy age at release differs from ticket lifetime and from age at completion.

At most $B$ offers may be declined anywhere in the sequence. This is an integer bound on counts, not a statistical forecast. For integer rate $C$ in kbit/s and a nonnegative fixed serial delay $s$ per connection, a job of $x$ bytes consumes $8000x+Cs$ scaled time units. Divide by $C$ for microseconds. The single shared serializer pools both directions and permits no concurrency. Propagation, retransmission, computation and network packetization are absent unless represented by the imposed delay. The delay is a sensitivity variable, not an observed round trip. Main comparisons use $s=0$, $D=50$ ms and $A=1$ second.

## How the original optimization changes

Rates are minimum integer kbit/s. A fixed plan keeps its predetermined full and offer positions even after a decline. The expiry bitmap schedules a full exchange on the first job whose release falls outside the prior full job's age window, assuming every offer succeeds while constructing it. A decline only makes this bitmap fresher. The old optimum is the specific minimum-count bitmap produced by the original solver at the smallest zero-decline rate. It is one feasible baseline, without a claim that every equally good bitmap is equally robust.

| Sweep profile | B | Fixed expiry | Fixed old optimum | Adaptive at K | At K + 1 | Adaptive unrestricted |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Direct | 0 | 2,257 | 2,200 | 2,248 | 2,200 | 2,200 |
| Direct | 1 | 3,567 | 3,478 | 3,553 | 3,478 | 3,438 |
| Direct | 2 | 3,967 | 3,967 | 3,937 | 3,937 | 3,908 |
| Intermediate | 0 | 3,071 | 2,994 | 3,059 | 2,994 | 2,994 |
| Intermediate | 1 | 5,195 | 5,065 | 5,176 | 5,065 | 5,026 |
| Intermediate | 2 | 5,772 | 5,772 | 5,742 | 5,742 | 5,712 |

Here $K=1,087$ is the smallest full count allowed on the path where all offers succeed. The two count limits apply only to that path. Every allowed decline history must still meet the age and service bounds. The unrestricted optimum needs at least $K+1$ full jobs on the all-accepted path at $B=0$ and at least $K+2$ at $B=1,2$. The solver verifies $K+2$ suffices in all six cells. A single possible decline raises the direct optimum by 56.3%, far more than the 2.14% saved by allowing one additional full job in the original zero-decline calculation. These percentages address different decisions.

On the 4,500-release tomography clock $K=1,078$. The unrestricted direct rates are 2,088, 3,174 and 3,615 at $B=0,1,2$. The corresponding intermediate rates are 2,842, 4,640 and 5,267. The actual values change markedly. On the sweep, adding 5 ms of fixed delay to every connection increases the direct rates at $B=0,1$ to 2,686 and 4,198. [The sensitivity output](results.json) includes 1, 5, 10 and 20 ms.

## A sharp certificate requiring no scheduling solver

**Proposition.** Suppose a block of $m$ consecutive jobs attains the integer all-full capacity bound, and $H\ge F$. Then at most $m$ possible declines suffice to eliminate any guaranteed reduction in rate relative to always authenticating in full. If a plan with at most $m-1$ declines fits one integer rate lower, the first such budget is exactly $m$.

**Proof.** The block from $a$ to $z$ must fit into the interval of width $W=t_z+D-t_a$. At zero serial delay, an all-full block requires rate at least $\lceil 8000mF/W\rceil$. With $m$ possible declines, consider the permitted history in which every offer in the block is declined and every other offer succeeds. Even an adaptive policy must then spend at least $F$ bytes at each position of the block. The same lower bound applies. The always-full plan attains it by hypothesis. With fewer possible declines, the set of histories shrinks, so feasibility of a cheaper plan at $m-1$ proves the converse. For a general positive delay replace $W$ by $W-ms$, which must be positive. ∎

| Experiment | One-based block | W (µs) | m | All full, direct / intermediate | Witness at m − 1, direct / intermediate |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sweep | 10,362–10,368 | 153,240 | 7 | 4,341 / 6,346 | 4,298 / 6,283 |
| Tomography | 2,758–2,761 | 96,300 | 4 | 3,947 / 5,770 | 3,946 / 5,768 |

[The witness checker](saturation.py) verifies the all-full rate by forward replay. For the converse it offers tickets only in that block and authenticates in full everywhere else. Even on uninterrupted acceptance the last offer is only 128,240 or 163,540 µs after the previous full release. It enumerates the 127 and 15 possible block outcomes with at least one acceptance, respectively, and checks all deadlines across the entire trace. The last column gives the minimum rate for these particular witness plans. Other policies may improve on them. The small tomography margins illustrate sensitivity to rate quantization.

## Exact adaptive feasibility

**Theorem.** For fixed $C$ and $B$, worst-case deadline feasibility on $n$ ordered jobs can be decided in $O(n(B+1))$ arithmetic operations and at most that much space.

**Proof.** Let $f,r,h$ be scaled durations for the three modes in table order. After job $j$, let $L_j(l,b)$ be the latest scaled finish consistent with its deadline and a feasible continuation, given last full release $l\le j$ and up to $b$ more declines. Infeasible labels are minus infinity. Earlier finishes can wait, so each feasible set is a lower interval. At $j=n$ all labels equal $C(t_n+D)$. For a transition to $i=j+1$ define

$$
X=L_i(i,b)-f,\qquad Y=L_i(i,b-1)-h,\qquad Z_l=L_i(l,b)-r.
$$

Set $Y=+\infty$ when $b=0$. A full job admits a start through $X$. A permitted offer must permit both possible continuations, so its bound is $\min(Y,Z_l)$. Omit this action if $t_l<t_i-A$. Take the larger available action bound. If it is below $Ct_i$ the label is infeasible. Otherwise cap it at $C(t_j+D)$ to obtain $L_j(l,b)$. The first full is feasible exactly when $L_1(1,B)-f\ge Ct_1$. This induction accounts for every future acceptance and decline history. It also constructs a policy. On a certified history choose full whenever the actual scaled start fits $X$, and offer otherwise. This recovers feasibility without optimizing counts.

For the running time, labels are nondecreasing in $l$ because moving the full stamp later never removes a future choice. Store runs of equal values of $L_j(l,b)-jr$ as a deque, in increasing stamp order. Subtracting $jr$ cancels the shift by $r$ in the acceptance continuation. Access the last label in each relevant deque before changing it, scanning budgets downwards. Remove the last stamp $i$. The expired stamps form a prefix computable by one monotone pointer. An offer that cannot meet the release bound or cannot improve on full can also be discarded on a prefix. If the decline bound alone is below the release or no better than full, replace the entire deque with the capped full value, using minus infinity if full cannot meet release. Otherwise write the full value on the rejected prefix and cap the surviving labels at the lesser of the decline and previous-job deadline bounds, in shifted units. This cap changes a suffix only. Splitting boundary runs and replacing prefixes and suffixes adds only a constant number of runs per step. Charge each removed run to its insertion. Summing over $B+1$ deques proves the bound. ∎

[reserve.py](reserve.py) exposes the feasibility check, the scaled direct thresholds through its policy function, and the count-constrained test. This is an offline calculation even though it adapts to observed declines. The unconstrained policy chooses full whenever it fits and can spend more bytes than necessary. Implementations must replan on unexpected arrivals or state changes.

**Count constraint.** On the accepted path retain the earliest finish for each pair of last full stamp and count. Earlier completion dominates because it can idle. Before an offer at $i$ check the actual start against $L_i(i,B-1)-h$ if $B>0$. This is necessary and sufficient for the branch with the first decline there, since no further count limit applies on that branch. Test the accepted branch by advancing its finish with $r$. A deliberate full updates the stamp and count. Thus all allowed histories are covered, partitioned by the first decline or none. The least additional full count after a stamp follows by placing a full job at the first uncovered release and repeating. Moving an earlier full to that release cannot uncover previous requests and can only extend coverage. Pruning any prefix whose count plus this minimum exceeds its limit is exact. With $M$ the largest age-window population and $u$ allowed extra full jobs above $K$, at most $M(u+1)$ distinct pairs survive per slot since count plus remaining minimum lies between $K$ and $K+u$. This extra forward scan costs $O(nM(u+1))$ operations in addition to the feasibility test.

**Fixed policies and inversion.** For a predetermined age-legal bitmap, retain the worst finish by remaining prefix allowance. A deliberate full advances every label from the later of release and prior finish. An offer takes the worse of acceptance at the same allowance and decline from one lower allowance. Taking the larger finish is exact by monotonicity. Higher rates shorten service on every branch, making binary search exact. If even the stalls alone consume the entire time of some block, no finite rate fits. Otherwise finitely many blocks have strictly positive residual time and a sufficiently high finite rate always works.

## When can repeated declines cost no more than one?

For the fixed first-after-expiry plan, [a linear scan](spacing.py) computes the worst finish when releases of declined offers must be separated by a minimum time. At one second of freshness and 50 ms deadlines, the one-decline rate covers repeated declines separated by at least 29,081 μs on the sweep and 20,321 μs on tomography. These minima agree across the two trust paths. At one microsecond less, a pair of declined offers can exceed the bound. The thresholds describe the given release clocks. A historical gap supplies no guarantee about future endpoints.

See Sections 17–18 for the proof and [spacing results](spacing.json) for the 3,812 small-case checks and full replays. The tomography clock is from the full-state tomography client request timestamp CSV in the same deposit. Both clocks use relative creation times. All checks use hashes of the source archive and timing tables.

## Reproduce and scope

Use Python 3.12, Bash and the parent study directory intact. No extra package is needed for the algorithm tests. Run from this extension folder. The last two commands read the same 75.7 MB archive. The last also recompiles the C probe with OpenSSL headers and libraries.

~~~sh
bash verify.sh
python3 -B ../link_trace.py link.zip --download
bash verify.sh link.zip
REMEASURE=1 bash verify.sh link.zip
~~~

The verifier runs the equivalent of these checks for an existing archive. Do not enable Python optimization, as tests use assertions.

~~~sh
set -eo pipefail
python3 -B test_reserve.py | cmp - tests.json
python3 -B replay.py link.zip | cmp - results.json
python3 -B second.py link.zip | cmp - second.json
python3 -B saturation.py link.zip | cmp - saturation.json
python3 -B spacing.py link.zip | cmp - spacing.json
~~~

The independent small-case game tree checks 5,580 exhaustive parameter cells and 2,000 seeded cases. It explores the returned policy branches on feasible cases and checks count caps separately. Another 500 threshold checks are a subset of the seeded cases. [second.py](second.py) also uses an explicit stamp-by-budget computation without the deque to test both sides of every unrestricted field threshold at budgets 0–2 and the saturation boundary for both trust profiles. This tests the optimization separately from the trace and duration assumptions.

The comparison concerns classical authenticated control traffic. No physical quantum device, vendor network or third-party service was tested. The two clocks are retrospective inputs collected under sequential experimental feedback. Real arrivals might respond to changed service. The model makes no throughput forecast for a deployed quantum network. A connection pool, parallel workers, host affinity or an operational bound per short interval would change the feasible histories.

## Related research and reuse

- [AWS Security Blog, 25 November 2026](https://aws.amazon.com/blogs/security/make-post-quantum-cryptography-updates-routine-with-aws-lc/) discusses managed endpoint ticket acceptance and post-quantum authentication. Those measurements concern different algorithms and chains.
- [RFC 9846, July 2026](https://www.rfc-editor.org/rfc/rfc9846.html) defines the protocol behavior. Our service age and decline count are additional operational assumptions. [OpenSSL ticket policy](https://docs.openssl.org/3.5/man3/SSL_CTX_set_num_tickets/) documents the server-side ticket setting.
- [A Systems-Level Performance Study of Post-Quantum TLS with ML-KEM and ML-DSA in Modern OpenSSL](https://doi.org/10.3390/info17111098) and [Predicting transport-induced latency thresholds in post-quantum TLS 1.3 and QUIC handshakes](https://arxiv.org/abs/2612.12600) address implementation and transport effects. Here the question is a deadline guarantee over repeated offers.
- [Bold and Goerigk](https://doi.org/10.1007/s10951-024-00828-7) study recoverable robust single-machine scheduling with a different objective and recovery model. This extension fixes job order, observes outcomes after each offer and resets the freshness stamp when an offer becomes a full exchange. No claim of priority is made.
- Original code is [MIT licensed](LICENSE). The manuscript and external records have separate terms. Credit the [original dataset](https://doi.org/10.4121/16912522.v1) when reusing these derived schedules.

## Build the paper

Run two passes of pdflatex on main.tex in the paper directory with TeX Live, Latin Modern and the AMS packages. The source includes the references. For the first edition's experiments follow the [original instructions](../README.md). All new calculations run locally.
