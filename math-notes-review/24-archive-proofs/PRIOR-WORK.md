# Prior research for Paper 24

**23 December 2026 · Working paper pending author and independent review**

The question is how a verifier should spend a fixed number of slots on a complete partition of a signed archive to minimize its maximum online multiproof size. A second contract limits any singleton proof. The follow-up optimization minimizes routine workload traffic subject to both guarantees.

## First pass · Proof representations, serving and cache placement

I searched for “Merkle multiproof worst case number of hashes”, “compact ranges signed archive”, “Merkle proof cache placement upper layers”, “selective verification subroots” and “Merkle caps cached hashes”. I compared what each client knows in advance, the costs it pays at query time and the treatment of multiple positions.

| Source | What it contributes | Boundary for this study |
|---|---|---|
| Ramabaja and Avdullahu, [Compact Merkle Multiproofs](https://arxiv.org/abs/2002.07648) | A compact representation for proving several leaves. | Indexing and proof serialization already have direct precedents. Our unit is an auxiliary digest with positions known. |
| Ethereum consensus specifications, [Merkle proof formats](https://github.com/ethereum/consensus-specs/blob/master/ssz/merkle-proofs.md) | A deterministic rule for selecting auxiliary nodes. | The basic proof operation is established. The archive here has a different format. |
| Transparency.dev, [Compact ranges](https://github.com/transparency-dev/merkle/blob/main/docs/compact_ranges.md) | Representing and combining aligned commitments, including inclusion proofs. | The optimization here covers all positions before a request is known. |
| [MerkleCap documentation](https://docs.rs/qp-plonky2-core/1.6.0/qp_plonky2_core/merkle_tree/index.html) | Keeping an entire level shortens authentication paths. | It gives the natural equal-depth reference for perfect sizes. |
| [FastVer](https://badrish.net/papers/fastver-sigmod2021.pdf), Section 4 | Caches both data and authentication records for online integrity checks with updates. | We assume a fixed root, a full disjoint partition and no adaptation between batches. Its workload, update and eviction problem is broader. |

The extreme count for a fixed layout alone would be a weak novelty claim. The revised objective makes the placement a decision variable and charges only online helper digests, with installation accounted for separately.

## Second pass · Direct challenges to the mathematical claims

I searched again for “worst case quote size Merkle verification path”, “exact maximum Merkle multi proofs”, “nonuniform cap optimal cut cache multiproof”, “sum of k largest functions”, “tree knapsack dynamic programming” and “caching unbalanced layers batch multiple paths”. I specifically looked for the optimization over unequal-depth partitions and separate service guarantees.

- Boyar, Erfurth, Larsen and Niederhagen, [Quotable Signatures for Authenticating Shared Quotes](https://arxiv.org/abs/2212.10963), [full text](https://imada.sdu.dk/u/kslarsen/Papers/Resources/BELN23p/paper.pdf). Proposition 1 analyzes the worst verification path for a quote of a given length. Proposition 2 treats contiguous quotes. The position effect and basic bounds must be credited.
- [Merkle Multi-Proofs](https://xn--2-umb.com/25/merkle-multi-proof/), 16 October 2025. This is the closest explicit numerical comparison. It gives extrema and distributions and considers verifier-side caps. It studies random openings with replacement and a level-based cap for verification work. The uncached perfect-size maximum in our model overlaps the known extremal calculation in the sparse regime. We require distinct positions, consider dense queries, and preinstall a movable cover. We do not claim an original uncached formula.
- Ogryczak and Tamir, [Minimizing the sum of the k largest functions in linear time](https://doi.org/10.1016/S0020-0190%2802%2900370-8). The positive-part threshold representation is standard. Our application needs an integer split reward and an admissible partition.
- Johnson and Niemi, [On Knapsacks, Partitions, and a New Dynamic Programming Technique for Trees](https://doi.org/10.1287/moor.8.1.1). Allocating a budget subject to earlier choices has a long literature. We make no claim on the underlying optimization method.

The candidate mathematical contribution is the threshold reward for splitting an authenticated interval, the exact constrained minimax value, and the formula for the gap between equal and optimized partitions when the slot count and request size coincide. The workload extension combines a hard allowance and a separately priced routine query schedule. Its dominance pruning is standard. A reviewer should check for equivalent results in authenticated indexes, proof caching, ordered weighted optimization and packet scheduling. Two targeted searches cannot establish priority.

## Implementation sources and replication scope

The [frozen manifest](https://github.com/edgaruribe369/ntt-conformance-results/blob/74ebded4a494abfbba4c314541b08f58bf57b048/math-notes-review/SHA256SUMS) is the only archive data. No actual query traffic was collected. See [NIST FIPS 186-5](https://csrc.nist.gov/pubs/fips/186-5/final), [PyCA elliptic curve signatures](https://cryptography.io/en/latest/hazmat/primitives/asymmetric/ec/) and [Node.js crypto](https://nodejs.org/api/crypto.html) for signature context. The fresh fixture checks compatibility and arithmetic. It provides no security certification or evidence of external endorsement.
