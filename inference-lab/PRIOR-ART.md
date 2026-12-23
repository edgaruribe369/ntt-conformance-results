# Literature comparisons and open questions

Edgar Uribe · 22 December 2026

These working papers position individual claims against the closest publications located in targeted searches. The references in the PDFs give further sources. Distinct wording, an unindexed manuscript or an equivalent model in another field can defeat a novelty search.

## Exact routing

[Exact label-tree prediction](https://www.cs.put.poznan.pl/kjasinska/pubs/www-workshop.pdf) already uses probability bounds. [Parallel uncertainty queries](https://arxiv.org/abs/2101.05032) already characterize the interval certificate and study rounds at fixed width. [BEAVER](https://arxiv.org/abs/2512.05439) also uses deterministic probability reasoning. Our target is the additive cost of grouping probes of one request into a fixed number of rounds. The two-moment inversion in Sections 6–8 and the leading correction near two ranks per round in Section 16 are the main candidates for further comparison. The measured fast path follows from an elementary bound.

## Causal padding

[Hard distortion constraints](https://arxiv.org/abs/1806.00063), [constrained padding](https://arxiv.org/abs/2108.01753), [dependent retrievals](https://www.usenix.org/conference/usenixsecurity24/presentation/jain) and [NetShaper](https://www.usenix.org/conference/usenixsecurity24/presentation/sabzi) address related privacy objectives. The question here is how a no-lookahead sender changes the optimum with a fixed length observer and one active slot. Section 14 considers a dominant increment at any fixed position. Extending the ordering result to several simultaneously active slots is open in this work.

## Shared tool checks

[Boolean evaluation](https://arxiv.org/abs/2208.03810), [maximum closure](https://doi.org/10.1287/mnsc.22.11.1268) and [adaptive consistency](https://aclanthology.org/2023.emnlp-main.761/) are established precedents. We characterize when an inclusion-based comparison loses nothing for all weights on specified supports, including after further observations. The practical question is whether saved external calls outweigh planning when a real service can batch queries.

## How to challenge a result

Please identify the exact theorem or measurement, a prior statement or counterexample, and the assumptions needed to compare them. For a timing report give the host, runtime and compiler, workload, full control, repeated pass timings and the number of changed decisions.
