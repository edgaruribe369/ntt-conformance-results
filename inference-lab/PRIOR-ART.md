# Literature comparisons and open questions

Edgar Uribe · 22 December 2026

These working papers position individual claims against the closest publications located in targeted searches. The references in the PDFs give further sources. Distinct wording, an unindexed manuscript or an equivalent model in another field can defeat a novelty search.

## Exact routing

[Exact label-tree prediction](https://www.cs.put.poznan.pl/kjasinska/pubs/www-workshop.pdf) already uses probability bounds. [Parallel uncertainty queries](https://arxiv.org/abs/2101.05032) already characterize the interval certificate and study rounds at fixed width. [BEAVER](https://arxiv.org/abs/2512.05439) also uses deterministic probability reasoning. Our target is the additive cost of grouping probes of one request into a fixed number of rounds. The two-moment inversion in Sections 6–8 and the leading correction near two ranks per round in Section 16 are the main candidates for further comparison. The measured fast path follows from an elementary bound.

## Causal padding

[Hard distortion constraints](https://arxiv.org/abs/1806.00063), [constrained padding](https://arxiv.org/abs/2108.01753), [dependent retrievals](https://www.usenix.org/conference/usenixsecurity24/presentation/jain) and [NetShaper](https://www.usenix.org/conference/usenixsecurity24/presentation/sabzi) address related privacy objectives. The question here is how a no-lookahead sender changes the optimum with a fixed length observer and one active slot. Section 14 considers a dominant increment at any fixed position. Extending the ordering result to several simultaneously active slots is open in this work.

## Shared tool checks

[Boolean evaluation](https://arxiv.org/abs/2208.03810), [maximum closure](https://doi.org/10.1287/mnsc.22.11.1268) and [adaptive consistency](https://aclanthology.org/2023.emnlp-main.761/) are established precedents. We characterize when an inclusion-based comparison loses nothing for all weights on specified supports, including after further observations. The practical question is whether saved external calls outweigh planning when a real service can batch queries.

## Private precision menus

[Hard distortion](https://arxiv.org/abs/1806.00063) gives the support-only covering question. [Wu, Wagner and Suh](https://arxiv.org/abs/2004.08035) previously derived deterministic schemes and mixtures for staircase costs at fixed maximal leakage. [Dependent rounding](https://doi.org/10.1016/S0167-6377(99)00010-3), [directional median optimization](https://doi.org/10.1016/j.ejor.2005.06.080) and [half-subset cover gaps](https://ac.informatik.uni-freiburg.de/teaching/ss_19/aa/solutions/solution01.pdf) are also precedents. Sections 3–11 separate those tools from our common-simulator conversion, interval case and mean portfolio penalty. The applied study reuses [Turn It Up, Then Round](https://github.com/edgaruribe369/fair-merge/blob/9506c99cb05350da55eaccd8a80725576a0a567e/paper/Turn-It-Up-Then-Round.pdf) and compares full threshold curves using the archived disagreement counts. Neither global priority nor out-of-sample quality is established.

## Count privacy for early exits

[Quantile normalization](https://doi.org/10.1093/bioinformatics/19.2.185), [rank-based group fairness](https://arxiv.org/abs/2006.07286) and [conformalized fairness](https://papers.neurips.cc/paper_files/paper/2022/file/4b52b3c50110fc10f6a1a86055682ea2-Paper-Conference.pdf) are close precedents for aligning samples. Our worker must dominate the original counts. Sections 3–6 use [complete sufficiency](https://doi.org/10.1111/j.2517-6161.1957.tb00262.x) to obtain a converse. Sections 7–12 address the ordered joint law with repeated and mixed labels. The sharp discrepancy between individual thresholds and a feasible common pair is the most specific claim to compare. [Perfect privacy](https://arxiv.org/abs/1712.08500) explains the group-blind baseline. The reference cost and optimal mixed batches of length three or more remain open here.

## Reusing reference observations

[Dwork and Ilvento](https://arxiv.org/abs/1806.06122) already exhibit unequal second moments under composition. [Bates et al.](https://arxiv.org/abs/2104.08279) and [Gazin et al.](https://arxiv.org/abs/2310.18108) show how calibration creates dependence across repeated predictions. [Finite simulation using Bernstein coefficients](https://doi.org/10.1145/2133390.2133396) and [multiparameter Bernoulli factories](https://arxiv.org/abs/2202.07216) are established ideas. Here two possible live sources must give a common output, and an actual live short request is necessary for each short release. The specific results to compare are Sections 3–5 on memoryless reuse, Sections 7–9 on the three-request gain and Sections 12–14 on exactly when the single-request rank rule is optimal. The paper distinguishes these claims from the broader ideas of non-composition and stochastic domination.

## Many-group routing

[One-sided bounded noise](https://people.csail.mit.edu/devadas/pubs/one_sided_noise.pdf), [optimal fair post-processing](https://proceedings.mlr.press/v202/xian23b.html) and [Bernoulli factories](https://arxiv.org/abs/2202.07216) provide related formulations. The finite worker has to place its output inside the actual live mask while equalizing the ordered distribution across all label sequences. Compare Sections 3–7 for the balanced critical window, Sections 8–10 for the small balanced optima, and Sections 11–13 for the full pair region. The same limiting constant in [contention resolution](https://arxiv.org/abs/1105.4593) concerns a different constraint. The full triple construction in Sections 14–15 is optimal only within a specified family under the stated conditions.

## TLS padding with changing traffic

[RFC 9846](https://www.rfc-editor.org/rfc/rfc9846.html) specifies TLS records and padding. [Reed and Reiter](https://arxiv.org/abs/2108.01753) cover constrained padding with unknown demand. [Jain, Reed and Reiter](https://www.usenix.org/conference/usenixsecurity24/presentation/jain) address dependent object retrievals. [Chen et al.](https://arxiv.org/abs/2206.00129) study transfer of group parity under distribution shift. The [working paper](tls-padding/TLS-Padding.pdf) makes a narrower claim about a fixed number of fresh observations and two output lengths. Compare Sections 3–5 on the forced-event lower bound and balanced budget with Sections 6–12 on the full pair optimizer and its exact diameter. The [advisory review](tls-padding/ADVISORIES.md) concerns published issues and the limits of the positive-path tests.

## Order privacy on one stream

[Message APIs for TLS](https://www.microsoft.com/en-us/research/wp-content/uploads/2017/08/191.pdf) and [multi-record padding](https://datatracker.ietf.org/doc/html/draft-pironti-tls-length-hiding-02) predate this work. The [order paper](record-order/Record-Order.pdf) studies permutations with an unchanged multiset when flush boundaries are invisible. Compare the deterministic reduction and common-residue optimum in Sections 3–6, the shared public choice in Section 7 and the bounded saving for fixed capacities in Section 13. [Commutation of words](https://doi.org/10.1017/CBO9780511566097.004) and [numerical semigroups](https://doi.org/10.3390/sym11111406) provide classical tools.

## Pooling across replies

The [pooled study](pooled-replies/Pooled-Replies.pdf) has visible block ends and private group labels. It uses [stochastic dominance](https://arxiv.org/abs/1909.03740) and the related [visible-position controller](multigroup-routing/Many-Groups.pdf). The specific candidates for review are the all-size conditional gap in Sections 6–7 and the approximation in Sections 8–10. The repacking control in Sections 13–14 separates changes in record count from reductions in padding. The two new studies reuse the same certificate catalog and TLS library.

## A ceiling for every size in an interval

[The interval study](record-sizing/Record-Sizing.pdf) asks how a rule fitted to a list of files transfers to every integer length in a specified range. [Go's dynamic record sizing](https://go.googlesource.com/go/+/fa3543e33782fd90e0a8f36366d9889d39a7575e) and [OpenSSL fragment limits](https://docs.openssl.org/3.5/man3/SSL_CTX_set_split_send_fragment/) affect how application writes turn into records. [NetShaper](https://www.usenix.org/system/files/usenixsecurity24-sabzi.pdf) models timing and traffic observations under a broader privacy objective. Compare the exact interval certificate in Sections 3–6, the greedy fragmentation model in Section 8 and the price of the hard ceiling in Section 11. The study makes no claim of historical priority.

## How to challenge a result

Please identify the exact theorem or measurement, a prior statement or counterexample, and the assumptions needed to compare them. For a timing report give the host, runtime and compiler, workload, full control, repeated pass timings and the number of changed decisions.
