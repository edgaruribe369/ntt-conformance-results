# Can an operator count an entangled pair as delivered?

Edgar Uribe · Industry research note · 23 December 2026

[Access deadlines](../quantum-authorization/) · [Forecast precision](../quantum-forecast/) · [Public papers](../papers/)

A photonic detection, a controller's success message and a pair available to an authorized application are three different events. A useful service report would say how many requests reached the last event before their deadlines and what quality statement applies to that same group. The two figures can be difficult to combine even if each is sound on its own.

## What the experiments and interfaces establish

| Source | Published result or interface | Consequence for measurement |
| --- | --- | --- |
| [Cisco switch announcement, 23 April 2026](https://newsroom.cisco.com/c/r/newsroom/en/us/a/y2026/m04/cisco-introduces-universal-quantum-switch-advancing-the-path-to-a-quantum-network.html) and [controller description, 6 October 2026](https://blogs.cisco.com/news/quantum-networking-gets-a-control-plane) | Cisco describes research prototypes. Its switch can reconfigure in as little as 1 ns. Its [controller architecture](https://outshift.cisco.com/blog/quantum/cisco-quantum-network-controller) coordinates retries, memories, timing and statistical quality assessment. | Measure the interval from request to usable delivery separately from switch time. A retry can succeed after an earlier reservation has expired. |
| [Craddock et al., PRX Quantum 7, 043028 (2026)](https://doi.org/10.1103/4xr6-2w3d) | The Qunnect and Cisco work analyzes swapping between remote photon sources on deployed New York fiber. Figures 3 and 5 compare coincidence selection, rates and a Bell statistic. | Specify coincidence selection and operating point together. A measured swapping rate or polarization fidelity alone cannot establish an application delivery rate. |
| [Harvard and AWS](https://aws.amazon.com/blogs/quantum-computing/delivering-quantum-information-a-field-deployed-quantum-network/), [Nature (2024)](https://doi.org/10.1038/s41586-024-07252-z) | The team demonstrated networked quantum memories on deployed metropolitan fiber. | A quality estimate needs a reference time. A pair can spend time in memory after generation. |
| [Stolk et al., Science Advances (2024)](https://doi.org/10.1126/sciadv.adp6442), [data](https://doi.org/10.4121/983e4771-1d12-457f-a98e-fab3a2959288) | For the two nodes, photon travel to the midpoint took roughly 52 and 73 μs, followed by similar return delays for the herald. The experiment reports 0.022 events per second for real-time heralding at its predefined 15 ns detection window. | A detection window, propagation delay and service rate answer different questions. A retrospective coincidence count cannot stand in for this feedback loop. |
| [Pompili et al., npj Quantum Information (2022)](https://doi.org/10.1038/s41534-022-00631-2), [data](https://doi.org/10.4121/16912522) | A two-node network stack used 20 ms scheduling bins and measured approximately 10 ms of link-layer overhead. | Report scheduling and device latencies separately. These measurements belong to that implementation. |

The rows describe different platforms. None of the numbers can be added across rows to obtain a new system benchmark. This note reviews public results. It contains no vendor-system or hardware tests.

## Three questions worth testing

**1. How many deliveries are timely under every calibrated clock history?** Cisco's public [time synchronization interface](https://github.com/outshift-open/quantum-hal/blob/1b0dfcc64d500f77d93ea2fe3224b1b54b8d29b6/proto/hal/adapters/timesync/v1/timesync.proto#L329-L344) records a numerical offset in nanoseconds that can be positive or negative, a timestamp, a validity field and auxiliary metrics. Its [validity states](https://github.com/outshift-open/quantum-hal/blob/1b0dfcc64d500f77d93ea2fe3224b1b54b8d29b6/proto/hal/adapters/timesync/v1/timesync.proto#L151-L159) distinguish measurements from estimates during holdover. These public definitions are pinned to an 18 December 2026 revision.

A testbed can record the reference identity, calibration interval, residual error and drift bound alongside these fields. With no justified error bound, mark timing unresolved. Compare an independent worst case for each event against the worst count consistent with one shared clock history. Use a separately calibrated clock as a check. [NIST time-of-flight measurements](https://www.nist.gov/publications/single-photon-time-flight-measurements-benchmarking-time-transfer-quantum-networks) report uncertainty below 2 ps at one second integration over a deployed 120 km loopback. This result cannot serve as a universal one-event clock bound.

**2. What quality survives deadline and authorization filters?** Fix the endpoint pair, target state, time of evaluation and eligible request population before the run. Preserve the count of unique deliveries after removing duplicate retries and reconciling the two endpoint acknowledgments. Compare a directly validated quality bound for those deliveries against the aggregate-only bound below. This measures the practical value of collecting quality evidence stratified by waiting time.

**3. How much delivery time remains after a security policy transition?** Compare operator-authorized authentication and key establishment profiles in an offline, controlled interoperability test. Keep request volume, retry policy and endpoint authorization rules fixed. Measure fresh and reused sessions separately, including policy checks, renegotiation or restoration where applicable. Count each request once after enforcing both authorization and delivery deadlines. Report any unresolved result. A gain that requires relaxing the required security profile is ineligible.

For this last question [RFC 9340, §§6.1 and 8](https://www.rfc-editor.org/rfc/rfc9340.html#section-6.1) distinguishes application and network security. The QKD-specific [ITU-T X.1716](https://www.itu.int/rec/T-REC-X.1716/en) and [X.1717](https://www.itu.int/ITU-T/recommendations/rec.aspx?lang=en&rec=16169) address authorization and management security. Their scope does not automatically extend to entanglement services. For classical migration, [NIST IR 8547](https://doi.org/10.6028/NIST.IR.8547) provides transition guidance. [ML-KEM](https://csrc.nist.gov/pubs/fips/203/final) establishes key material. [ML-DSA](https://csrc.nist.gov/pubs/fips/204/final) is a signature standard. An operator must identify the negotiated protocol and authentication policy separately.

## A sharp limit on claims from aggregate quality

Let a fixed cohort contain $N$ pairs evaluated at the same declared stage against the same pure Bell target. Use squared fidelity, the target overlap $f_i$ between zero and one. Suppose there is a valid lower bound $F$ on the cohort mean and a lower bound $g>0$ on the count that is timely and eligible. The two bounds must apply jointly to the same cohort. No assumption about the correlation of timeliness and quality is needed.

The best universal lower bound on the mean overlap of the timely, eligible subset is

$$
L = \max\left(0, 1 - \frac{N(1-F)}{g}\right).
$$

**Proof.** Total infidelity is at most $N(1-F)$. Every subset has no greater total infidelity because each term is nonnegative. Divide by the actual subset size, which is at least $g$, and subtract from one. For tightness take a subset of exactly $g$ pairs. Give the others overlap one. Give each selected pair overlap $L$, realizable as a mixture of the target and an orthogonal Bell state. The cohort average is at least $F$ and the selected mean equals $L$. This establishes sharpness given only the two stated bounds.

**Illustration.** If a cohort of 1,000 has a lower mean bound of 0.90 and at least 900 deliveries qualify, the guaranteed subgroup mean is only 8/9. To certify 0.89 on those two pieces of information alone would require at least 910 qualifying deliveries. These numbers are illustrative. They do not describe a vendor.

**Statistical limits.** A tomography point estimate is insufficient. Using measurements from sacrificial test pairs to lower-bound the quality of the service cohort requires a justified sampling model and finite-sample analysis. If the fidelity and count bounds have respective failure probabilities at most $a$ and $b$, the combined claim has failure probability at most $a+b$ by the union bound. A clock estimate with unknown coverage does not supply $b$. A mean guarantee says nothing certain about an individual pair, key secrecy or a particular protocol's security.

**Check the arithmetic.** Run `python3 -B selection.py` with Python 3.12. The [standard-library check](selection.py) compares 308 combinations of cohort size, count floor and aggregate bound against exhaustive enumeration on overlaps 0, 1/2 and 1 through seven pairs. Enumerating all ordered sequences and all prefix lengths covers every subset after relabeling. The general result rests on the proof above. The [MIT license](LICENSE) applies to the original code.

## Prior work and scope

[SLA-aware distribution](https://doi.org/10.1109/VTC2026-Fall68024.2026.11758516) and [fidelity-age scheduling](https://arxiv.org/abs/2602.09562) already address latency and quality. [Worst-case subgroup evaluation](https://proceedings.neurips.cc/paper/2021/hash/908075ea2c025c335f4865f7db427062-Abstract.html) provides a broader precedent for selection effects. [Reliable entanglement verification](https://arxiv.org/abs/1302.1182) addresses inference from finite data. The inequality here is elementary. The research opportunity is to measure how much an operator can learn by recording timing, authorization and quality for the same cohort. These are pilot proposals and carry no claim of priority.
