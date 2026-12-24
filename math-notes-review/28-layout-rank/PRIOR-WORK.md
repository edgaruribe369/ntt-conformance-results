# Prior research for Paper 28

**23 December 2026 · Two targeted reviews · Pending external assessment**

The target question is the least number of fixed rational linear measurements of a log of complete page sets that always permits selecting an optimal bounded-width partition. The study also asks how to reuse a price report at a different fixed count of chunks.

## Pass one · Workload representation and systems

I searched for workload-driven vertical partitioning, contiguous partitioning under total communication cost, chunking and read amplification, previous-occurrence distinct counting, SQLite VFS caches and encrypted paging. I compared objective functions, the information assumed available, and the unit of accounting.

| Source | Relevance and limit |
|---|---|
| Amossen, [Vertical partitioning of relational OLTP databases using integer programming](https://arxiv.org/abs/0911.1691) | Workload-dependent placement and query costs have substantial precedent. The feasible placements and replication rules differ from fixed-order file intervals. |
| Ahrens, [Contiguous Graph Partitioning for Optimal Total or Bottleneck Communication](https://arxiv.org/abs/2007.16192) | Ordered partition costs and detection of repeated data within a part have close analogues in sparse matrix computations. We do not claim the partition dynamic program or local occurrence counting as a discovery. |
| Muthukrishnan, [Efficient Algorithms for Document Retrieval Problems](https://www.researchwithrutgers.org/en/publications/efficient-algorithms-for-document-retrieval-problems/) | Counting or reporting distinct labels using neighboring occurrences underlies the gap representation. For us each query supplies one label at every page it touches. |
| [SQLite virtual file systems](https://www.sqlite.org/vfs.html), [SQLite3 Multiple Ciphers](https://utelle.github.io/SQLite3MultipleCiphers/docs/architecture/arch_vfs/), [sqlite_web_vfs](https://github.com/mlin/sqlite_web_vfs) | VFS interception, caching and encrypted reads are established engineering. The [Paper 26 lab](../26-range-contracts/trace/) is a controlled read-only measurement fixture. |
| [Paper 23](../23-encrypted-ranges/) and [Paper 26](../26-range-contracts/) | When each read is priced separately, endpoint counts suffice for contiguous reads. Charging a chunk once for a query that issues several reads changes the measured quantity. Page marginals can then lose the optimal decision. |

The proposed contribution concerns the minimum dimension of a report that supports the decision. A fast optimizer given all interval costs would not by itself answer that question.

## Pass two · Equivalent mathematics and challenges to the claim

The second pass removed encryption terminology. I looked for fixed-length path incidence rank, affine hulls of cardinality-constrained path polytopes, banded acyclic cases, identifiability from path costs, linear query reconstruction, potential differences, and rank bounds for optimal decisions under a finite loss matrix.

- Stephan, [Facets of the (s,t)-p-path polytope](https://arxiv.org/abs/math/0606308), and Kaibel and Stephan, [On cardinality constrained cycle and path polytopes](https://arxiv.org/abs/0710.3036). Their work makes a direct connection to affine dimension. Our constant nonzero row sum means matrix rank is one higher than the affine dimension. The complete directed instances have more possible steps than ordered, bounded-width partitions. The proof here counts exactly which endpoints and repeated prefix lengths survive.
- Dahl and Realfsen, [The cardinality-constrained shortest path problem in 2-graphs](https://onlinelibrary.wiley.com/doi/abs/10.1002/1097-0037%28200008%2936%3A1%3C1%3A%3AAID-NET1%3E3.0.CO%3B2-B), and [Stephan's dissertation](https://webdoc.sub.gwdg.de/ebook/dissts/Berlin_TU/Stephan2009.pdf), especially the chapter on projection and hop constraints. These are close prior work on restricted ordered cases. Statements about an upper limit on steps or a particular two-step family need to be reconciled with exactly k intervals and an arbitrary maximum width. The prefix argument uses conventional telescoping potentials.
- Li, Hay, Rastogi, Miklau and McGregor, [Optimizing Linear Counting Queries Under Differential Privacy](https://people.cs.umass.edu/~mcgregor/papers/10-pods.pdf). The row-space argument for linear query reconstruction is well established. No privacy guarantee follows from the exact report in this study.
- Ramaswamy and Agarwal, [Convex Calibration Dimension for Multiclass Loss Matrices](https://www.jmlr.org/papers/v17/14-316.html). The geometry of loss differences near a full tie is a close conceptual precedent. The paper here restricts measurements to fixed rational linear forms on integer workloads and permits unrestricted decoding. The positive mixture that equalizes interval charges is the model-specific step.

## What remains to review

The candidate result combines a closed rank count including the three-chunk exception, an explicit positive rational tie for every affine block charge with positive coefficients, and exact transfer across budgets with one additional scalar. The full-coverage construction is dimension-optimal in its stated regime. It can be redundant at extreme counts.

Two searches cannot establish priority. An external reviewer should specifically compare the general banded fixed-length dimension calculation with polyhedral projection work and test whether the positive tie is already implicit in decision elicitation results. The measurements concern a particular local system. The 384 SQL queries do not prove the theorem or establish the need for 1,799 counters on that restricted workload.
