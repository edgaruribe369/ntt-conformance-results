# TLS client Finished on a shared uplink

## Protocol boundary

The client first receives and validates the server authentication block and server Finished. It then emits a client Finished. In this model completion means the end of serialization plus fixed transit of the complete client Finished to the server. Receipt excludes server verification time. Under RFC 9846 §4.5.3 the receiver must validate Finished before treating the handshake as complete. The ordinary application-data rule follows the exchange of both Finished messages, with specified early-data and server-first exceptions. Section 4.7.1 allows session tickets after completion or earlier where its conditions permit. The local C fixture put its replacement ticket in a fourth flight. Neither client certificate authentication nor ticket delivery belongs to this modeled three-flight objective.

- [RFC 9846 §4.5.3, Finished](https://www.rfc-editor.org/rfc/rfc9846.html#section-4.5.3)
- [RFC 9846 §4.7.1, New Session Ticket Message](https://www.rfc-editor.org/rfc/rfc9846.html#section-4.7.1)

## Shared-uplink scheduling counterexample

Uplink service is nonpreemptive at the whole-flight level. At each service decision, a ready client Finished has priority over every waiting ClientHello, with FIFO inside each class. Downlink service is FIFO by the ClientHello order. Transit is constant on each of the three legs. The rates are hypothetical and only apply to these modeled flights. A packetized policy, transport feedback, other traffic and implementation processing are outside the model.

The example uses three ticket offers with uplink lengths 1,658 and 80 bytes per job from the measured direct-trust profile. The middle offer declines initially, so the server sends 1,329, 10,156 and 1,329 bytes. The releases are 0, 5 and 10 microseconds. Every one-way transit takes 100 microseconds.

| Uplink kbit/s | Downlink kbit/s | Outcomes | Three server receipt times in microseconds | Maximum release-to-receipt delay |
|---:|---:|---|---|---:|
| 1,000 | 120,000 | Accepted, declined, accepted | 27,268 / 41,172 / 41,812 | 41,802 |
| 1,000 | 200,000 | Accepted, declined, accepted | 27,268 / 27,908 / 42,065.16 | 42,055.16 |
| 1,000 | 120,000 | All accepted | 27,268 / 27,908 / 42,100.60 | 42,090.60 |

The first two ClientHellos end at 13,264 and 26,528 microseconds. The first client's Finished then occupies 26,528–27,168 microseconds. In the 120 Mbit/s middle-decline case, the middle client's Finished becomes ready at 27,405.066… microseconds, just after the third ClientHello has taken the uplink. That ClientHello ends at 40,432. The remaining two Finished flights run consecutively. In the faster-downlink case, the middle Finished becomes ready at 27,134.24 microseconds and gets the next uplink slot. The third ClientHello then leaves its own Finished waiting for a separate server flight, producing the extra unhidden transit and serialization delay. At 120 Mbit/s with all offers accepted, the middle Finished becomes ready at 26,816.6 microseconds and causes the same order change.

The exact replay in measured_anomaly.py uses integer scaling and rational output. A deadline of 42,000 microseconds is met at 120 Mbit/s with a middle decline and missed at 200 Mbit/s for the same outcome. It is also missed when replacing the middle decline with an acceptance at 120 Mbit/s. Therefore bandwidth bisection and the assumption that every additional decline increases worst latency are invalid for this shared-uplink policy. All-accepted is still one legal outcome in an at-most-declines guarantee. This example does not assert that hardware became slower or that a measured deployment favors particular TLS outcomes.

## Adjacent literature

- Wang, Sethi and van de Velde, *Minimizing makespan in a class of reentrant shops*, Operations Research 45(5), 702–712, 1997. The topology here is their chain-reentrant shop with two machines and objective specialized to worst release-to-receipt delay under a fixed rule. [DOI 10.1287/opre.45.5.702](https://doi.org/10.1287/opre.45.5.702)
- Weiss, *Stability of a simple re-entrant line with infinite supply of work: The case of exponential processing times*, JORSJ 47(4), 304–313, 2004. The same first-machine, second-machine, first-machine topology and last-buffer-first preference are established. The paper's exponential model and stability question differ from this deterministic finite-latency test. [DOI 10.15807/jorsj.47.304](https://doi.org/10.15807/jorsj.47.304)
- Lin, Günzel, Shi, Seidl, Chen and Chen, *Scheduling Periodic Segmented Self-Suspending Tasks without Timing Anomalies*, IEEE RTAS 2023, 161–173. An adjacent timing-anomaly result for priority-based segmented tasks whose readiness times can move forward. Those results concern segmented self-suspending tasks and their enforcement policies, not TLS. [DOI 10.1109/RTAS58335.2023.00020](https://doi.org/10.1109/RTAS58335.2023.00020)
- Graham, *Bounds for Certain Multiprocessing Anomalies*, Bell System Technical Journal 45(9), 1563–1581, 1966. Classical precedence-constrained scheduling anomalies. [DOI 10.1002/j.1538-7305.1966.tb01709.x](https://doi.org/10.1002/j.1538-7305.1966.tb01709.x)
- Spieksma and Woeginger, *The no-wait flow-shop paradox*, Operations Research Letters 33(6), 603–608, 2005. A faster stage can increase optimal makespan under a no-wait constraint. Our effect relies on a fixed work-conserving priority rule and allows waiting. [DOI 10.1016/j.orl.2004.10.007](https://doi.org/10.1016/j.orl.2004.10.007)
- Le Boudec and Thiran, *Network Calculus*, §1.3, nonpreemptive priority example. A high-priority flow can incur blocking proportional to the size of the currently serialized lower-priority item. That service curve takes arrivals as inputs. The Finished arrival process here is generated by the earlier shared and downstream services. [Book PDF](https://leboudec.github.io/netcal/latex/netCalBook.pdf)
