# Quantum network security and operations

**Edgar Uribe · 23 December 2026 · 12 working papers**

[Industry context and sources](../quantum-services/) · [Versioned PDFs and citations](../papers/) · [BibTeX](../research.bib) · [RIS](../papers/papers.ris)

A controller can check every command and still return a late result. A key store can support ordinary traffic and still have no time to change routes. A TLS client can minimize total bytes and still require a faster channel. These papers give an operator a way to test each distinction before making a service commitment.

## Three revised papers for replication

The ranking weighs who can act on the result, how directly the data support it and whether a follow-up could distinguish competing explanations. It is an editorial assessment. All twelve are preprints with internal mathematical and computational checks. External peer review, field validation and adoption remain open.

### 1. Quantum controller security

[When Should a Quantum Link Recheck Access? · v2](https://github.com/edgaruribe369/ntt-conformance-results/blob/7341a5fdb0f8bdbac2be6d58c267828c6eec0a49/quantum-authorization/extension/Quantum-Authorization-v2.pdf) · [Reproduce](../quantum-authorization/extension/) · [Cite](../papers/cite/Quantum-Authorization-v2.bib) · [v1](https://github.com/edgaruribe369/ntt-conformance-results/blob/e981cdb5a19bd0b476757ed64640a76b16332591/quantum-authorization/Quantum-Authorization.pdf)

**Second edition.** The one-pause controller cut policy queries from 84,304 to 69,537 over 413,053 simulated gates. It permits one 250 μs hold per request. A separate release-only decision rule allows at most one delayed release per 100 consecutive requests. Transferring its cap to 4,500 tomography requests on the same apparatus saved 10.19% of queries. Removing long waits left less than 1%. Neither rule permits stale approval. See Sections 13–21.

[Cisco describes a controller](https://outshift.cisco.com/blog/quantum/cisco-quantum-network-controller) that can retry and reinitialize operations automatically. An operator needs to distinguish two promises after access changes. When will new commands stop? What can happen to work already admitted?

On the [Delft experiment clock](https://doi.org/10.4121/16912522.v1), a hypothetical 20 ms rule leaves 453.259 seconds of summed possible change times that yield a late outcome even with checks at every dispatch. A schedule with hindsight attains the same minimum with 61,458 of the 402,553 checks. That count is an offline benchmark. No access changes were observed.

**What to test next.** In an authorized testbed, keep a common request ID across retries. Record policy decision, dispatch, outcome, cancellation and release to the application separately. Compare systems that can withhold a late delivery with those that cannot. Withholding changes what the user receives and leaves physical completion time unchanged. A hardware cancellation guarantee would change the bound.

### 2. QKD route changes without service interruption

[When Can a Key Relay Change Routes? · v2](https://github.com/edgaruribe369/ntt-conformance-results/blob/7341a5fdb0f8bdbac2be6d58c267828c6eec0a49/relay-handoff/extension/Relay-Handoff-v2.pdf) · [Reproduce](../relay-handoff/extension/) · [Cite](../papers/cite/Relay-Handoff-v2.bib) · [v1](https://github.com/edgaruribe369/ntt-conformance-results/blob/0d3628bf9c8813381a4a0a619c76d947056f5e1d/relay-handoff/Relay-Handoff.pdf)

**Second edition.** A uniform rule that restores ordinary stock at every handoff can be unnecessarily strict. In the earlier-held COW replay with boundary-rounded overlaps, guaranteeing service for repeated transitions required 18,371 seconds between overlaps, compared with 36,791 for restoring the baseline stock. At three hours every group of three fits, yet a specific group of four fails. Under an exact 600-second overlap with a smaller single-event capacity, even two can fail. See Sections 9–14.

[BT and Toshiba describe routed keys in London](https://www.toshiba.eu/solutions/quantum/wp-content/uploads/resources/London-Quantum-Secured-Metro-Network.pdf). [ITU-T Y.3804](https://www.itu.int/rec/T-REC-Y.3804-202504-I/en) describes QKD network control and management. An operator with two already approved routes can ask which change windows preserve service through recovery.

In a model using [railway key-rate measurements](https://doi.org/10.5281/zenodo.15873852), ordinary minimum storage allows a ten-minute overlap at 16,378 of 16,549 possible starts on COW and none of 11,046 on T12. The replay holds earlier rates across gaps, assumes 0.95 normalized ordinary demand and doubles it during overlap. These are separate supply histories. The study observed no actual route changes.

**What to test next.** Compare aggregate demand and recharge at one authorized relay before, during and after a planned change. Compute predicted start windows before inspecting service outcomes. Reject the shared-store model if ordinary charges depend on the active route. Measure recovery after the overlap, since a change can end before its cost is visible.

### 3. Post-quantum TLS capacity planning

[Scheduling Fresh TLS Authentication · v2](https://github.com/edgaruribe369/ntt-conformance-results/blob/7341a5fdb0f8bdbac2be6d58c267828c6eec0a49/refresh-capacity/extension/Refresh-Capacity-v2.pdf) · [Reproduce](../refresh-capacity/extension/) · [Cite](../papers/cite/Refresh-Capacity-v2.bib) · [v1](https://github.com/edgaruribe369/ntt-conformance-results/blob/0d3628bf9c8813381a4a0a619c76d947056f5e1d/refresh-capacity/Refresh-Capacity.pdf)

**Second edition.** The revised experiment adds 88 local exchanges and a second arrival clock. With a directly trusted leaf and a 50 ms deadline, one possible ticket decline raises the minimum guaranteed rate from 2,200 to 3,438 kbit/s on the sweep. Permitting seven anywhere in that trace removes the guaranteed rate advantage. Four suffice on tomography. In contrast, a fixed expiry plan needs only its one-decline rate if declines are sufficiently separated. The relevant times are releases of affected requests. These bounds give no estimate of decline frequency or observed throughput. See Sections 10–19.

[AWS reports the different costs of key exchange, authentication and resumption](https://aws.amazon.com/blogs/security/make-post-quantum-cryptography-updates-routine-with-aws-lc/). The study asks when to obtain a fresh server certificate exchange if resumption is already permitted. Its age limit is an additional local rule, separate from [TLS ticket lifetime](https://www.rfc-editor.org/rfc/rfc9846.html#section-4.7.1).

In the first edition we measured 99 OpenSSL exchanges and applied those sizes to hypothetical reconnects paced by Delft releases. Under a one-second age limit and 50 ms deadline, allowing one additional full exchange and changing placement lowered the minimum from 2,248 to 2,200 kbit/s. The first-after-expiry rule already matched the best rate in 23 of 36 scenarios. Only bytes and timestamps were measured.

**What to test next.** Start with the operator's real number of eligible reconnects. Test persistent connections as a baseline. Compare the same trust policy and chain under actual ticket acceptance, packetization, round trips and loss. The pooled byte budget can cease to predict service time when flights in opposite directions overlap.

## Nine related studies

| Rank | Decision and paper | Result and boundary | Reuse |
| ---: | --- | --- | --- |
| 4 | [How Many Deliveries Were on Time?](../shared-clock/Shared-Clock.pdf) | With a 20 ps window radius, a common fixed correction bounded by 20 ps and zero jitter, at least 702 timing agreements are guaranteed. Only 23 are identifiable individually. These are optical observations. | [Tests](../shared-clock/) · [Cite](../papers/cite/Shared-Clock.bib) |
| 5 | [Key Expiry Without Guesswork](../key-expiry/Key-Expiry.pdf) | On T12 at modeled demand 0.95, changing how samples fill gaps lowers required capacity from 207.48 to 176.55 normalized rate-seconds while increasing the required lifetime from 470 to 610 s. | [Tests](../key-expiry/) · [Cite](../papers/cite/Key-Expiry.bib) |
| 6 | [What Arrived Before the Deadline?](../timely-fidelity/Timely-Fidelity.pdf) | Joining time and measurement records gives 5,077 raw parity matches within 100 ms. Selected margins alone permit 4,244–6,308. A single raw parity score cannot certify fidelity. | [Tests](../timely-fidelity/) · [Cite](../papers/cite/Timely-Fidelity.bib) |
| 7 | [Forecast Precision in Quantum Key Networks](../quantum-forecast/Quantum-Forecast.pdf) | One unknown downward error can erase the worst-case storage benefit of preview under a specified assignment policy. The proof depends on the error set. | [Tests](../quantum-forecast/) · [Cite](../papers/cite/Quantum-Forecast.bib) |
| 8 | [When Should a Link Recalibrate?](../calibration-spacing/Calibration-Spacing.pdf) | A continuous path bound increases the offline segment counts from 6 and 9 to 11 and 12 under one modeled tolerance and drift regime. | [Tests](../calibration-spacing/) · [Cite](../papers/cite/Calibration-Spacing.bib) |
| 9 | [How Long Can Devices Wait for Each Other?](../coordinated-holds/Coordinated-Holds.pdf) | Flooring timestamps to milliseconds changes a modeled capacity of 46,301 to 50,551 operations. This crosses a proposed acceptance threshold with unchanged report streams. | [Tests](../coordinated-holds/) · [Cite](../papers/cite/Coordinated-Holds.bib) |
| 10 | [Matching Two Contributions Before a Deadline](../paired-contributions/Paired-Contributions.pdf) | Two normalized streams need 150 or 230 seconds of separation allowance under different interpolation rules. This concerns availability only. | [Tests](../paired-contributions/) · [Cite](../papers/cite/Paired-Contributions.bib) |
| 11 | [Which Wait Does a Customer See?](../residual-wait/Residual-Wait.pdf) | Only 106 requests exceeded a second. An observer arriving at a uniform time would find more than one second of incumbent work remaining on 19.89% of the timeline. | [Tests](../residual-wait/) · [Cite](../papers/cite/Residual-Wait.bib) |
| 12 | [Room for a Maintenance Pause](../maintenance-pauses/Maintenance-Pauses.pdf) | A one-microsecond guard change can reverse a modeled scheduling decision on a quantized clock. Client gaps can hide device work. | [Tests](../maintenance-pauses/) · [Cite](../papers/cite/Maintenance-Pauses.bib) |

## How these studies relate

Five studies use the [Pompili and Delle Donne et al. link experiment](https://doi.org/10.4121/16912522.v1), four use [Weiss's railway rates](https://doi.org/10.5281/zenodo.15873852), and three use [Stolk et al. metropolitan measurements](https://doi.org/10.4121/983e4771-1d12-457f-a98e-fab3a2959288.v1). Reusing records lets readers compare assumptions. It gives three experimental sources, not twelve independent deployments. Local software measurements are separate. No study tests a vendor network or implies an endorsement.

In the revised work, a second clock from the same Delft deposit is used for a transfer comparison. The TLS measurements come from two local harnesses. No record gives a production ticket refusal frequency or a vendor authorization trace.

The two matching papers are close relatives. Coordinated Holds chooses freely spaced start times for multiple streams. Paired Contributions assigns two supplies to fixed service requests. The storage papers separate a forecast error, a lifetime policy and an overlap during a route change. The three leading papers have distinct audiences and falsifiable next experiments. Extending those studies with an independent operator trace would add more evidence than another parameter sweep.

## Citing a result

Use the individual record for the result you apply. Each citation links to a fixed revision. Cite the original data creators separately for their measurements. [The catalog](../papers/) includes machine-readable records and PDF digests. Each project contains a PDF, LaTeX with references, tests, reuse terms and the assumptions needed to interpret the numbers. MIT applies to original code only. The manuscripts and third-party data retain separate terms.
