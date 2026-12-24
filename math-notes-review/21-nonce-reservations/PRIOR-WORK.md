# Prior research for Paper 21

Reviewed on 23 December 2026. The target question is the minimum number of sequence positions sufficient for a given completion target, unequal grant limits and a multiset of permitted interruptions with separate progress floors. We also asked whether a scheduler with full progress feedback can beat a fixed schedule in the worst case.

## Pass one · Standards and implemented practice

The first search used combinations of “nonce counter ahead nonvolatile checkpoint”, “sender sequence number persist reboot K”, “GCM deterministic construction”, “counter persistence across reboots block flash wear” and “SQLite WAL synchronous FULL”. We checked the numbered provisions, the storage assumptions and the application interfaces.

| Source | What is already established | Consequence for the study |
|---|---|---|
| D. McGrew, [RFC 5116, Sections 3.1–3.2](https://www.rfc-editor.org/rfc/rfc5116.html#section-3.1), 2008 | Save a future nonce in advance and use a fixed field with a counter. | Neither advance reservation nor fixed-field encoding is a novelty claim. |
| G. Selander and coauthors, [RFC 8613, Appendix B.1.1](https://www.rfc-editor.org/rfc/rfc8613.html#appendix-B.1.1), 2019 | A deployment example deals with nonvolatile writes, reboot and an explicit sequence advance. | We model a confirmed durable commit and do not model a separate bound on asynchronous flush delays. The lab implements no OSCORE protocol. |
| M. Dworkin, [NIST SP 800-38D, Sections 8 and 9](https://doi.org/10.6028/NIST.SP.800-38D), 2007 | The deterministic IV construction distinguishes context from invocation. Other key and implementation requirements also apply. | The fixture uses a single controlled writer context per key. Our quotas have no standing as cryptographic limits. |
| Hubble Network, [Persisting Counters Across Reboots](https://hubblenetwork.github.io/hubble-device-sdk/main/best-practices/counter-persistence.html) | Practical block sizing trades nonvolatile writes against unused values after a reset. | The first useful operation is a material boundary. A postcommit exit before that operation can waste a full grant under our contract. |
| SQLite, [synchronous pragma](https://sqlite.org/pragma.html#pragma_synchronous) | FULL in WAL mode asks for synchronization on each commit. | The experiment checks application process exits and confirms the upper endpoint after every reopen. Power cuts and storage rollback remain outside the test. |
| PyCA, [AESGCM](https://cryptography.io/en/stable/hazmat/primitives/aead/#cryptography.hazmat.primitives.ciphers.aead.AESGCM) | The authenticated encryption interface accepts nonce, message and associated data, with distinct nonces required under each key. | The exercise uses only documented successful operations on disposable data. |

The closest direct antecedent is the advance-storage example in RFC 5116. The motivating persistence problem is already explicit there. We found no reason to introduce a new counter format or encryption mode.

## Pass two · Search for the mathematics under different names

We then searched without the encryption terminology. Queries included “worst case checkpoint interval bounded number of faults”, “adaptive checkpoint placement completion time”, “budgeted uncertainty largest deviations”, “least majorized integer allocation capped”, “resource allocation minimax heterogeneous failures” and “production allocation balanced strategies”. This pass tests whether a proposed theorem is a familiar allocation result in a different application.

| Source | Overlap | Remaining distinction to evaluate |
|---|---|---|
| R. Bettati, N. S. Bowen and J.-Y. Chung, [Checkpointing Imprecise Computation](https://people.engr.tamu.edu/bettati/Papers/rtss92.pdf), 1992 | Bounded failures and optimization of worst-case checkpoint intervals have a long history. | Our cost is the irrevocable granted volume. We permit a separate integer limit per grant and count guaranteed progress on interrupted grants. |
| Y. Zhang, K. Chakrabarty and V. Swaminathan, [Energy-Aware Fault Tolerance in Fixed-Priority Real-Time Embedded Systems](https://www.cs.york.ac.uk/rts/docs/SIGDA-Compendium-1994-2004/papers/2003/iccad03/pdffiles/03c_4.pdf), Section 2.1, 2003 | The cost of evenly spaced checkpoints and repeat execution under bounded faults is explicit. | We compare a fixed list with an informed scheduler that can reorder heterogeneous opportunities and observe the type of each used exit. |
| A. Tamir, [Least Majorized Elements and Generalized Polymatroids](https://www.math.tau.ac.il/~atamir/least_95.pdf), 1995 | Simultaneous control of sorted sums and integer balancing have established general theory. | The balancing exchange in Section 3 is included for clarity. It proves a statement about fixed lists. A sequential lower bound additionally has to control lists chosen in response to outcomes. |
| D. Bertsimas and M. Sim, [The Price of Robustness](https://doi.org/10.1287/opre.1030.0065), 2004 | A cardinality budget selects the largest deviations. | With zero floors our fixed-plan loss is of this form. The lower bound for sequential choice under partial progress needs a separate argument. |
| [Finding optimal Stackelberg production strategies](https://arxiv.org/abs/2007.08447), 2020, abstract and [author manuscript](https://pure.tue.nl/ws/portalfiles/portal/153239889/ArXiv.pdf) | Balanced allocations also arise when the response is chosen after an initial allocation is visible. | Here a new action can depend on all previous grant outcomes. Interruptions have integer progress thresholds and a single-use constraint. We have not established a general equivalence between these models. |

### What the repository already covered

The [combined checkpoint study](../10-11-checkpoint-recovery/) and [key retirement study](../13-key-retirement/) motivate a distinction between physical progress and recorded state. The present paper advances a durable integer before any work and charges every position in a committed range. It studies the case where a prior guarantee changes the required allocation but feedback about the realized history need not improve the worst-case price.

### Claim left for external review

The candidate contribution is the combination of a sharp adaptive lower bound with arbitrary integral caps, partially productive exits and a common fixed list for any finite family of such profiles. The inverse formula handles the unrestricted per-grant case. We do not assert priority for balancing, largest-loss formulas, bounded-fault checkpointing, advance nonce reservation or the laboratory techniques.

The search was targeted, not exhaustive. A broader review should check sequential robust optimization, integer allocation under interdiction, and fault-tolerant scheduling with unequal service opportunities. The finite games verify the implementation on small instances. They neither establish publication priority nor replace expert review of the proof.
