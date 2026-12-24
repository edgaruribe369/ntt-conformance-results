# Literature checks and limits for mathematics papers 9 and 10

Edgar Uribe · 23 December 2026 · Working papers with AI assistance

## Corpus and selection

The [screening register](screening-5.csv) matches every numbered directory and Git tree ID in [Anthropic's original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes). We rechecked the 222 titles against that pinned tree, considered several candidate summaries, and read the relevant opening and technical sections of the two selected notes. This was a title-level screen of the whole collection, with closer reading of selected material. It was not a verification of the 222 proofs.

The new topics concern inference under partial information and computation under interruptions. Both ask what a user gains when the system must finish, how hidden costs change the comparison and which conclusions can be reproduced without specialized equipment. The application problems, experiments and mathematical extensions are independent of the source authors. We made no attempt to improve a cryptanalytic method or assess the hardness of any security assumption.

Both reviews began with the immediate application literature. A second search used related mathematical terminology to find work with similar results in other settings. Separate readers checked close precedents. The notes below distinguish direct overlaps, assumptions and remaining questions. No search establishes novelty.

## 9. Exact Decisions from Partially Read Attention Blocks

**Connection.** [Note 140](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/README.md) and its [classical simulation section](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/tex/simulation.tex) study which coordinates to query when approximating a bounded function. [Paper 9](09-certified-attention/main.pdf) uses geometric summaries of known keys and a deterministic decision criterion. It also revisits [paper 7](07-sequential-majority/main.pdf). A margin can sometimes be established from available information without assuming one in advance, at a price in index storage and possible full reads.

### First pass — early classification and certified attention

Search themes included *exact kernel discriminant analysis*, *nonoverlapping class density bounds*, *query-aware page selection*, *sparse attention mass certificates*, *mean key and Jensen gap*, and *exact interval softmax*.

- [Riegel, Gray and Richards (2008)](https://doi.org/10.1137/1.9781611972788.19) and [Richards et al. (2008), p. 10](https://arxiv.org/pdf/0809.3952) already give an exact early decision by separated kernel density bounds. The latter describes a binary classification application to astronomical sources.
- [Quest](https://arxiv.org/abs/2406.10774) uses query-specific page geometry. [Canopy](https://arxiv.org/abs/2612.21620) uses two-sided mass bounds and selective refinement. The latter was checked through indexed preprint material. [Penumbra](https://arxiv.org/abs/2612.23910) uses quantized individual keys to bound retained mass. These give different ways to spend memory on an index. Our box reader is a controlled comparison, not an implementation or ranking of these systems.
- [QUASAR, Appendix I.4](https://arxiv.org/html/2612.14231v1) bounds the gap between exponentiated mean and actual block mass using Jensen and Hoeffding. [Vertex-Softmax](https://arxiv.org/abs/2605.10974) solves the independent score-box linear objective. [Ataei, Theorem 7](https://arxiv.org/pdf/2611.00585) gives an exact fractional root for a fixed query and independent token uncertainty. An extra sum constrains those tokens jointly.

### Second pass — resource allocation, verification and query costs

We searched for *fixed-sum exponential majorization*, *logit correlations exact signed objective*, *discrete marginal allocation*, *priced interval refinement*, *two-element witness sets*, *cheapest sets under uncertainty* and *best-arm lower and upper confidence selection*.

- [Bianchi, Cornaro and Torriero, Corollary 6](https://arxiv.org/pdf/1105.1888) give the bounded fixed-sum extreme vector. [Patriksson (2008)](https://doi.org/10.1016/j.ejor.2006.12.006) reviews continuous separable allocation. [Federgruen and Groenevelt (1986)](https://doi.org/10.1287/opre.34.6.909) address greedy allocation. [Dinkelbach (1967)](https://doi.org/10.1287/mnsc.13.7.492) gives the fractional iteration. These are antecedents of the page solver.
- [Huang et al. (2017), §5](https://proceedings.mlr.press/v76/huang17a/huang17a.pdf) select the same lower-bound leader and upper-bound rival for stochastic best-arm identification. [Gupta, Sabharwal and Sen](https://arxiv.org/pdf/1108.5525) treat witnesses in interval selection. [Erlebach, Hoffmann and Kammer (2016)](https://doi.org/10.1016/j.tcs.2015.11.025) identify witness sets for comparisons of sums.
- [Halldórsson and de Lima (2021), Algorithm 3 and Theorem 26](https://arxiv.org/pdf/2012.09475) already use residual prices and a twofold guarantee in sorting with interval responses. The credit rule applies that argument after proving that one of two queue heads is necessary for a single winning class. Neither the price update nor the factor two is a priority claim.

**Remaining distinction.** The paper combines a coupled sum, sharp joint one-hot margins, a signed allocation and a count of threshold events. Its reader comparison separates guaranteed improvement over a fixed order from a uniform cost ratio to the least expensive realized prefix certificate. The positive two-key realization places the separation in the continuous softmax model. We did not find that collection of claims in an inspected source. A more general result on allocation or uncertainty could still subsume individual parts.

**Evidence.** The [data study](09-certified-attention/DIGITS.md) reproduces a fixed classifier on a new split of public digits. [Routing](09-certified-attention/ROUTING.md) fixes the page summaries and changes the schedule. [Batch costs](09-certified-attention/batch.csv) use actual requested-page sets. None is a deployment measurement of a transformer.

## 10. Checkpointing Under Deadlines and Write Budgets

**Connection.** [Note 162](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md) and its [introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/tex/intro.tex) describe recomputing old writes instead of retaining full history. The original space theorem allows exponential simulation time. [Paper 10](10-replay-budgets/main.pdf) studies a different replay cost, the time spent recomputing work after failures when a store admits only a bounded number of save requests.

### First pass — checkpoint placement and finite reservations

We searched for *optimal checkpoint selection*, *execution time distribution*, *equidistant checkpointing*, *deadline reliability*, *reservation expiry*, *failed writes* and *fault-tolerant real-time scheduling*.

- [Krishna, Shin and Lee (1984)](https://rtcl.eecs.umich.edu/rtclweb/assets/publications/1984/commacm84-krishna.pdf) already distinguish a deadline criterion from performance overhead. [Bougeret et al. (2011)](https://www.lirmm.fr/~bougeret/publis/sc2011.pdf) give periodic optimality for expected time in their exponential-failure setting.
- [Ryu and Park (2005)](https://opendl.ifip-tc6.org/db/conf/euc/euc2005/RyuP05.pdf) compare deadline reliability within equidistant strategies with immediate detection. [Benoit et al. (2024)](https://conferences.computer.org/sc-wpub/pdfs/SC-W2024-6oZmigAQfgJ1GhPL0yE3pS/555400a508/555400a508.pdf) study expected work in a fixed reservation. The new model pays only for completing a specified target. Its fixed schedules charge failed save attempts as well as successful ones.

### Second pass — joint orders and adversarial interruption budgets

The second search used *stochastic dominance or majorization for restart lengths*, *joint failure count and write budget*, *adaptive checkpointing worst-case execution time*, *minimax reserve*, *k failures* and *deadline probability under conditional hazard bounds*.

- [Bettati, Bowen and Chung (1992)](https://people.engr.tamu.edu/bettati/Papers/rtss92.pdf) treat bounded failures and imprecise computation. [Zhang, Chakrabarty and Swaminathan (2003)](https://cecs.uci.edu/~papers/compendium94-03/papers/2003/iccad03/pdffiles/03c_4.pdf) derive a square-root choice for equidistant protection against a known number of faults. The fixed-plan square-root law has a clear predecessor.
- The applied scales were checked against the [Llama 3 report, §3.3.4 and Table 5](https://arxiv.org/pdf/2407.21783), [TrainMover](https://www.usenix.org/conference/osdi26/presentation/lao) and a [Google Cloud engineering report](https://cloud.google.com/blog/products/ai-machine-learning/using-multi-tier-checkpointing-for-large-ai-training-jobs). They concern different systems. A historical rate is insufficient to bound the conditional risk in every future time slot.

**Remaining distinction.** The combination to compare is simultaneous ordering by time, attempted saves and interruption count, a policy under a conditional hazard ceiling, and explicit asymptotic reserve coefficients with and without a fixed write budget. We found no inspected source covering that whole combination. The discrete policy assumes immediate detection, rollback to the most recent durable checkpoint and the failure and recovery conventions in the paper. Repeated writes, variable restore rates or overlapping saves need a fresh model.

**Evidence.** The paper's frontier and stress calculations are generated by an exact finite model, with independent small-instance enumerations. The training example mixes published scales with specified hypothetical inputs. No live job was interrupted, scheduled or benchmarked.

## Reproduction

From the mathematics directory run `python3 -B verify-fifth.py`. Each paper includes a local guide. The two-pass searches are documented comparisons, not a systematic survey of every publication or a proof of originality. Both manuscripts are working papers requiring author and independent review.
