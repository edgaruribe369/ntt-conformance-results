# Prior work for Paper 25

**Reviewed 23 December 2026 · Two targeted searches · Publication priority remains unverified**

The question is when a partial report about a first wave can reduce the worst volume of nonreturnable reservations needed across two waves. We require some lane to be able to complete in both waves. We also ask how many distinct messages suffice for optimal follow-up decisions.

## Pass one · Allocation and storage contracts

I searched for two-stage robust resource allocation under uncertain constraints, the adaptivity gap for static policies, incomplete observations and information discovery. I separately checked the documented interfaces for advance storage, writer contention and authenticated round trips.

| Source | Prior result or practice | Implication |
|---|---|---|
| [Awasthi, Goyal and Lu, On the Adaptivity Gap in Two-stage Robust Linear Optimization under Uncertain Constraints](https://optimization-online.org/2014/12/4706/) | Compares static and adjustable solutions for uncertain packing coefficients, including approximation results under row and column restrictions. | The value of adaptation and large gaps have substantial precedent. We ask for an exact integer covering price for a specified pair of related service sets. |
| [Vayanos, Georghiou and Yu, Robust Optimization with Decision-Dependent Information Discovery](https://arxiv.org/abs/2004.08490) | Later actions must respect which observations are available. | We use exogenous masks and a fixed two-wave structure. The underlying information principle is established. |
| [Tamir, Least Majorized Elements and Generalized Polymatroids](https://www.math.tau.ac.il/~atamir/least_95.pdf) | Simultaneous balancing of partial sums has a general mathematical theory. | Balancing at a fixed total is familiar. Comparing the two neighboring integer levels when the total is free needs a further argument. |
| [RFC 5116, Section 3.1](https://www.rfc-editor.org/rfc/rfc5116.html#section-3.1) and [RFC 8613, Appendix B.1.1](https://www.rfc-editor.org/rfc/rfc8613.html#appendix-B.1.1) | Saving future nonce or sequence state and handling restart are explicit precedents. | We make no claim on the idea of advance reservation. |
| [NIST SP 800-38D](https://csrc.nist.gov/pubs/sp/800/38/d/final) and [PyCA AESGCM](https://cryptography.io/en/latest/hazmat/primitives/aead/) | Standard deterministic invocation construction and authenticated encryption interface. | The lab uses only fresh keys and distinct committed positions. No application bound supersedes key lifecycle rules. |
| SQLite [transactions](https://www.sqlite.org/lang_transaction.html), [WAL](https://www.sqlite.org/wal.html) and [synchronous setting](https://www.sqlite.org/pragma.html#pragma_synchronous) | Immediate transaction contention and synchronization settings. | The trial forces a real busy response and verifies committed range order on one host. It cannot establish behavior under machine failure. |

The closest earlier study in this collection is [Paper 21](../21-nonce-reservations/). That lower bound assumes that every interruption can be assigned to any eligible grant. A shared completing lane across two waves rules out some assignments. Feedback becomes valuable in this different uncertainty set.

## Pass two · Challenging the gap and the message bound

I repeated the allocation search using “static versus adaptive policies”, “two-stage uncertain matrix”, “availability”, “covering” and “partial observation”. I also searched for a mathematical equivalent of the communication result using one-sided subset representations, covering numbers, asymmetric string guessing and advice complexity.

- [Boyar, Favrholdt, Kudahl and Mikkelsen, The Advice Complexity of a Class of Hard Online Problems](https://arxiv.org/abs/1408.7033), [full manuscript](https://findresearcher.sdu.dk/ws/files/141250448/The_Advice_Complexity_of_a_Class_of_Hard_Online_Problems.pdf), Section 3.1. This is the closest communication precedent. Covering designs already convert the number of positive positions and an allowed superset size to advice bounds. Here the affordable set size at layer s is the floor of d² divided by 2d−s. The layer allowance follows from the cost of delivering an unmet quantity, and a common message can serve several layers using different amounts per lane.
- [Gordon, Kuperberg and Patashnik, New Constructions for Covering Designs](https://arxiv.org/abs/math/9502238). The covering quantities themselves have a substantial literature. Our asymptotic upper bound uses a basic probabilistic covering argument. The nine-lane construction uses an ordinary incidence matching and an explicit set of incompatible reports.

The candidate claims for further review are the exact integer threshold with delayed labeled reports, the induced asymptotic information law including its second term, and the exact 246-message optimum under the stated oversupply convention. Neither search establishes priority. Equivalent formulations may occur in robust scheduling, lossy set representation, constrained recourse or coding for resource allocation. The two local campaigns and finite checks establish reproducibility within the fixture. They cannot establish novelty or a real service guarantee.
