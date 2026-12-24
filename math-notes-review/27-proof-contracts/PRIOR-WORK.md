# Research record for Paper 27

**23 December 2026 · Two targeted literature checks · Publication priority unresolved**

The target question is how many disjoint interval digests one static client must retain to meet multiple worst-case proof limits. In the all-size problem each limit equals the best a size-specific client can guarantee with a fixed number of slots plus a common allowance.

## First pass · Prior proof costs, caps and caching

I searched for Merkle multiproof verification size, cached top levels, cap height, variable-depth layouts, partial covers, worst-case proof limits at multiple batch sizes, and archive verification bandwidth. I repeated the search with terms covering prefix ranges, online proof maintenance and fixed thresholds. The following sources shaped the definition.

| Source | What is established | What this study changes |
|---|---|---|
| Ramabaja and Avdullahu, [Compact Merkle Multiproofs](https://arxiv.org/abs/2002.07648) | Compact representations for proving multiple leaf inclusions. | The verifier already holds a complete cover and optimizes the placement of the retained digest blocks. |
| Boyar, Erfurth, Larsen and Niederhagen, [Quotable Signatures for Authenticating Shared Quotes](https://arxiv.org/abs/2212.10963) | Worst-case verification paths for quotes depend on positions and length. | We ask for one preinstalled cover to meet a list of bounds under all allowed position sets. |
| [Merkle Multi-Proofs](https://xn--2-umb.com/25/merkle-multi-proof/), 16 October 2025 | The analysis includes uncached extrema, distributions and verifier-side caps. | We compare a fixed layout to a planner that can preselect a different layout for each distinct batch size. We do not claim the underlying proof-size extremes. |
| [Compact ranges](https://github.com/transparency-dev/merkle/blob/main/docs/compact_ranges.md) and [MerkleCap module](https://docs.rs/qp-plonky2-core/latest/qp_plonky2_core/merkle_tree/index.html) | Aligned interval commitments and a level of cached digests are familiar objects. | A cover here can mix heights and must partition the whole archive. The comparison assumes no new information persists after a query. |

[Paper 24](../24-archive-proofs/main.pdf) is a direct predecessor. The integer marginal lists, split reward, single batch optimization with a singleton constraint, and minimum cost to achieve a fixed number of splits at one depth come from that study. Those results must remain credited. The calculation here targets arbitrary mixtures of limits and a common layout for the entire size curve. The public input, protocol and Node verifier are reused from Paper 24. The test checkpoint uses a new fixture key.

## Second pass · Equivalent optimization questions under other names

I searched for top-k and ordered optimization with simultaneous guarantees, common solutions for several objectives, resource augmentation, prefix-code state descriptions, depth counts, package merge, length-limited coding and dynamic programming with mixed constraints. I also checked whether the exact all-size gap could be an immediate restatement of a known fixed-level Merkle cap optimization.

- Ogryczak and Tamir, [Minimizing the sum of the k largest functions in linear time](https://doi.org/10.1016/S0020-0190%2802%2900370-8). The threshold representation for ordered sums is classical. Recovering a sum of positive parts by optimizing prefix length is a direct elementary duality. Neither identity by itself is an original claim here.
- Golin, Xu and Yu, [A Generic Top-Down Dynamic-Programming Approach to Prefix-Free Coding](https://arxiv.org/abs/0809.4577). Levels and integer counts are established ways to compress prefix-tree optimization. Our constraints are disjunctions across thresholds for the selected sizes. The finite solver exploits the order of minimizing thresholds and the short list of possible propagated lower requirements.
- Banchhor, Gajjala, Sabharwal and Sen, [Generalizations of Length Limited Huffman Coding for Hierarchical Memory Settings](https://doi.org/10.4230/LIPIcs.FSTTCS.2021.8). Memory-aware prefix-code design is relevant prior work. The objective and constraints differ from matching worst proof sizes against a size-specific oracle.
- Cao, Li and Ye, [Simultaneously Approximating All Norms for Massively Parallel Correlation Clustering](https://doi.org/10.4230/LIPIcs.ICALP.2025.40). This is a methodological comparison. Their work uses top-k objectives to reason about simultaneous approximation across norms. Our up-to-size curves are ordered sums of nonnegative helper increments. We increase a storage resource to meet the separate optima exactly, with an optional additive tolerance. No clustering result is transferred to the archive.

The most distinctive candidate claims are the polynomial finite-menu algorithm for a left-complete archive, the all-size storage computation, and the exact extremal ratio through its logarithmic correction for perfect sizes. A fuller survey should check majorization and universal optimization, particularly simultaneous resource augmentation for prefix-code profiles. A failure to find identical results under these search terms cannot establish priority.

## Evidence boundaries

The [public inventory](https://github.com/edgaruribe369/ntt-conformance-results/blob/74ebded4a494abfbba4c314541b08f58bf57b048/math-notes-review/SHA256SUMS) is the data source. Request positions are constructed, without production traffic. [PyCA](https://cryptography.io/en/latest/hazmat/primitives/asymmetric/ec/) and [Node.js](https://nodejs.org/api/crypto.html) provide the signing and verification interfaces. The claims concern storage and bandwidth under a prescribed inclusion protocol. No property of a cryptographic primitive or deployment is inferred from these tests.
