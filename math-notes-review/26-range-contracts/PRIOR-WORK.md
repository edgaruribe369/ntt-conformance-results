# Prior research for Paper 26

**23 December 2026 · Two targeted searches · Working paper pending author and independent review**

[Paper 23](../23-encrypted-ranges/) already showed how to price arbitrary aligned reads from their endpoint histograms, determine a layout's maximum excess and optimize nominal cost with a hard peak limit. This follow-up asks when equal chunks win **against every possible historical distribution** once a specified fraction of future calls can come from another distribution. The hard per-range limit and the possible request types are held explicit. A separate question is which layouts remain useful when that fraction is itself unknown.

## First pass · Robust storage, database design and deployed read behavior

The first pass searched for “robust physical database design workload change”, “robust partitioning workload variance future queries”, “worst expected read amplification optimal chunking”, “database uncertainty minimax range query costs” and “robust tuning workloads LSM”. We compared what is optimized, how the workload changes and whether the results impose a sharp byte bound on every interval.

- El Gebaly and Aboulnaga, [Robustness in Automatic Physical Database Design](https://ashraf.aboulnaga.me/pubs/edbt08robust.pdf), EDBT 2008. The paper considers robustness to optimizer errors and changing workloads in physical design. It is direct precedent for taking a second goal seriously when historical cost estimates are unreliable.
- Huynh, Chaudhari, Terzi and Athanassoulis, [Endure](https://arxiv.org/abs/2110.13801). Robust tuning with uncertainty about future workload mixtures is established storage research. Its design variables concern log-structured merge trees. Our comparison holds a byte-priced segmented representation fixed except for its partition.
- Li, Yiu and Chan, [PAW](https://cloudray8580.github.io/papers/ICDE2022.pdf), ICDE 2022. This is a particularly relevant comparison because it explicitly treats future workload variation during data partitioning. Our question concerns the least contamination level forcing uniform chunks across all nominal distributions under a separate worst-excess constraint. The paper does not claim the general idea of robust partitioning.
- The [Tink Streaming AEAD interface](https://developers.google.com/tink/streaming-aead) is an example of segmented authentication with defined parameters. Variable layout choices here are experimental. They cannot be transferred to a standardized format merely by changing its segment size.
- SQLite's [VFS API](https://www.sqlite.org/c3ref/vfs.html), [file methods](https://www.sqlite.org/c3ref/io_methods.html) and [database layout](https://www.sqlite.org/fileformat.html) distinguish low-level byte reads from high-level SQL requests. The [Multiple Ciphers VFS](https://utelle.github.io/SQLite3MultipleCiphers/docs/architecture/arch_vfs/) and [sqlite_web_vfs](https://github.com/mlin/sqlite_web_vfs) also show why file-layer encryption and caching should be treated as existing techniques. We measure a specific local controlled read path.

This pass redirected the contribution toward the exact dependence of the threshold on request support, the imbalance of the largest two widths and the distance between them.

## Second pass · Contamination neighborhoods, competing criteria and regret

The second pass searched without the storage terminology for “Huber contamination model minimax optimization”, “sum objective bottleneck weighted parametric combinatorial optimization”, “epsilon constrained Pareto frontier”, “minmax regret interval objective uncertainty”, and “equal partition threshold worst case expected cost”. I then searched again for direct overlap in robust chunking and interval-query overfetch.

- Huber, [Robust Estimation of a Location Parameter](https://doi.org/10.1214/aoms/1177703732), 1964. The contamination family is classical. See also [Collins and Wiens](https://sites.ualberta.ca/~dwiens/home%20page/pubs/epsiloncontamination.pdf) for a discussion of the model in robust design. In the finite request problem a worst contaminant can put all mass on one expensive request. This observation is immediate.
- Duin and Volgenant, [On weighting two criteria with a parameter in combinatorial optimization problems](https://doi.org/10.1016/j.ejor.2012.01.054), 2012. The paper treats all objective weights via constrained enumeration and a second parametric processing step, including a sum and a bottleneck objective. This is close methodological prior work. Our peak involves a pair of endpoint chunks. The code uses Paper 23's constrained solver and an ordinary lower envelope of affine costs.
- Candia-Véjar and coauthors, [Minmax regret combinatorial optimization problems](https://www.numdam.org/article/RO_2011__45_2_101_0.pdf), 2011. The benchmark against a scenario-aware optimum is standard. For an interval of contamination weights, the reduction to two endpoint tests follows immediately from convexity. Nondominated solutions missed by weighted sums are a known feature of discrete optimization. The reported contribution is a concrete SQLite instance in which that omission changes two decisions.

## Claim left for review

The strongest candidate is Theorem 2 in the paper. For divisible files in the stated parameter regime the universal transition fractions have closed forms for three pairs of request supports. A one-page right shift of selected boundaries gives the extremal nominal advantage for arbitrary ranges. With page-only histories the extremizer can instead move several pages from one chunk into successive neighbors. Changing the hard allowance by one tag can make a new deficit attainable. The two types of contamination can switch order as that allowance changes.

Neither literature pass establishes priority. Close equivalents may occur in robust sequence segmentation, interval covering, or parametric stability of discrete optima. The SQL work uses real software and previously published public records with a constructed workload. Exact reproduction of the planned and measured counts is evidence about this fixture only.
