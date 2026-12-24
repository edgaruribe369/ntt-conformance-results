# Two prior-work checks for Paper 22

**23 December 2026 · Working paper · Pending author and independent review**

The research question is whether complete signed receipts establish a quota of distinct eligible principals when groups of clocks share an unknown correction plus bounded local deviations. A second question asks how much can still be inferred after retaining only supports, eligible identities at one witness and intervals excluding the others. These searches concern application evidence and counting rules. The paper assumes ordinary signature verification has already succeeded.

## Pass one — Operational semantics

I searched standards and project documentation for threshold signatures by unique key ID, root key rotation, timestamp accuracy, short-lived certificate verification and the relation between clock intervals and event times. Representative searches included `threshold signatures unique key IDs old root new root`, `RFC 3161 accuracy timestamp interval` and `Sigstore signature bundle validity timestamp`.

| Source | Established point | Treatment in the paper |
|---|---|---|
| [The Update Framework, specification 1.0.37](https://theupdateframework.github.io/specification/v1.0.37/) | Key thresholds and handling multiple signatures for the same key are existing policy mechanisms. | Here the credited unit can span multiple key IDs and clock groups. This is a separate hypothetical policy. |
| [Sigstore bundle format](https://docs.sigstore.dev/about/bundle/) | Evidence about time can matter to later verification of signatures associated with short-lived certificates. | Our lab does not implement Sigstore or infer an approval event time from a bundle. |
| [RFC 3161, sections 1 and 2.4.2](https://www.rfc-editor.org/rfc/rfc3161.html) | Time-stamping supports proof of prior existence. Accuracy, where stated, bounds the time associated with the authority's issuance. | The source event needs its own justified time model. A signed reading alone cannot establish clock accuracy. |
| [RFC 5280, section 4.1.2.5](https://www.rfc-editor.org/rfc/rfc5280.html) | Certificate validity includes the endpoints. | The lab's half-open windows are application rules. Real adapters must first convert their own conventions. |
| [RFC 8032](https://www.rfc-editor.org/rfc/rfc8032.html), [Python cryptography](https://cryptography.io/en/latest/hazmat/primitives/asymmetric/ed25519/) and [Node.js crypto](https://nodejs.org/api/crypto.html) | Ed25519 and standard APIs already provide message signing and verification. | We exercise existing implementations with local fixtures. Signature verification and policy counting have separate outcomes. |

**Decision after pass one.** The engineering need for timestamp evidence, key rotation and duplicate handling is established. The study narrows its claim to exact counts in a specified uncertainty model. No change to a standard's trust policy is proposed.

## Pass two — Closest mathematical and monitoring work

I searched separately for `temporal constraint networks interval differences`, `monitoring distributed systems clock skew imprecise timestamps`, `authorization threshold clock uncertainty signatures approvals`, `minimum union choosing one subset per group`, `interval stabbing distinct colors` and `subset convolution max sum semiring`. The point was to look for prior formulations in which uncertain clock choices control distinct-set unions and compressed evidence.

1. [Dechter, Meiri and Pearl, Temporal constraint networks](https://doi.org/10.1016/0004-3702(91)90006-6) describe constraints on times and differences via intervals. Our feasible set is a special arrangement with one shared anchor. The interval feasibility and endpoint calculations use elementary instances of this older idea.
2. [Basin, Klaedtke, Marinovic and Zălinescu, On Real-time Monitoring with Imprecise Timestamps](https://people.inf.ethz.ch/basin/pubs/rv-imprecise14.pdf) consider ambiguity of observed times in temporal monitoring. A verdict stable across possible true times has clear prior motivation.
3. [Henry, Jéron, Markey and Roussanaly, Distributed Monitoring of Timed Properties](https://arxiv.org/abs/2410.00465) study distributed monitors with local clocks and incomplete information. Our input is a complete static projection of one change. The unknowns are group corrections. A single application objective allows explicit extrema and witness vectors.
4. [Björklund, Husfeldt, Kaski and Koivisto, Fourier Meets Möbius](https://arxiv.org/abs/cs/0611101) establish the subset-convolution context. The upper recurrence assigns each shared principal to one witnessing group and uses a conventional max-sum subset convolution. We do not claim a faster general convolution.
5. A [public combinatorial question about selecting sets by category](https://cs.stackexchange.com/questions/120407/select-at-least-one-from-each-category-to-minimize-union-np-hard-problem) illustrates prior discussion of the union objective itself. This is an informal comparison. No mathematical claim in the paper depends on it.
6. [Paper 18, When Is a Delayed Count Enough?](../18-delayed-counts/main.pdf) motivates the decision under partial knowledge. Here every receipt is present. The unknowns describe the shared structure of clock corrections and the identities that might count.

**Decision after pass two.** The strongest candidate contribution is Theorem 5, which identifies the largest guaranteed count compatible with a specified compressed record and constructs one receipt system attaining it for all feasible radii. The interval sweep itself is elementary. The claim depends on allowing arbitrary window multiplicity and retaining exactly the stated support and exclusion information. A fixed credential history may allow a tighter bound. The other results offer an explicit combination of exact extrema, shared-principal enumeration and a finite radius profile. Their ingredients have substantial precedent.

These are two targeted literature checks, without a systematic database review, external replication or assessment of publication priority. Different terminology in uncertain databases, robust optimization or temporal policy enforcement may hide close equivalents. A further review should compare the retained-report theorem against work on incomplete set-valued observations before making any claim of priority.
