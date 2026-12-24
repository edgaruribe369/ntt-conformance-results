# Prior work for mathematics papers 11 and 12

23 December 2026 · Working notes for author and independent review

## How the topics were chosen

We compared the paths and directory identifiers of the [original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes) with the existing register, then screened all 222 numbered titles again. The unnumbered collection introduction is excluded. The [register](screening-6.csv) records the depth of review. We revisited the summaries for 146, 162, 164, 201, 213 and 217. Screening does not mean reading or verifying every manuscript. We prioritized a specific unanswered question in the existing series and a separate problem where a mathematical bound can change a real decision. Both selections exclude TLS and graph theory.

- [Note 162](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md) describes replay as a way of recovering information. [Paper 10](10-replay-budgets/main.pdf) translated this into a scheduling problem. Paper 11 works on the remaining regime where admissions scale with the square root of job duration divided by save time. The note's simulation theorem does not imply the scheduling law.
- [Note 201](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit/README.md) motivates asking when aggregate constraints permit a realizable distribution. Paper 12 asks how much information a fleet monitor must keep to compare replication policies. Its probability model and data are separate from the note's coding problem.

These are targeted searches with a second pass using different terminology and adjacent disciplines. We compared the assumptions and outputs of close sources, including papers found independently during review. Publication on GitHub does not establish novelty, external validation or priority.

## 11. The Critical Write Budget for Checkpoint Recovery

### Pass one on fault-tolerant scheduling

Search terms included bounded faults, worst-case completion time, minimax checkpoint placement, optimal intervals with k failures, failure during checkpointing, deadlines and adaptive rollback.

- [Bettati, Bowen and Chung, 1992](https://people.engr.tamu.edu/bettati/Papers/rtss92.pdf), §3, and [Zhang, Chakrabarty and Swaminathan, 2003](https://cecs.uci.edu/~papers/compendium94-03/papers/2003/iccad03/pdffiles/03c_4.pdf) put the square-root tradeoff in prior work.
- [Zhang and Chakrabarty, DATE 2004](https://past.date-conference.com/proceedings-archive/2004/DATE04/PDFFILES/09B_3.PDF), around Fig. 1, include failures on the final save slot. Their equal-work spacing formula already gives the leading fixed-list comparison after adding the write quota. [Wei et al., ICCAD 2006](https://www.cecs.uci.edu/~papers/iccad06/papers/7A_2.pdf), Eq. 2.4, repeat it. We credit that calculation.
- [Zhang and Chakrabarty, DATE 2003](https://websrv.cecs.uci.edu/~papers/compendium94-03/papers/2003/date03/pdffiles/09e_3.pdf), §3, adapt spacing at rollback. [Melhem, Mossé and Elnozahy, 2004](https://people.cs.pitt.edu/~melhem/vita/doc/01261830.pdf), §§4.1–4.2, derive varying intervals under speed and deadline constraints. Adaptive spacing and shorter segments have precedents.

### Pass two on the meaning of a budget

Search terms included online checkpoint discrepancy, adjoint recomputation, limited writes, decreasing interval schedules, hard deadlines, dynamic programming with an interruption count and the proportional square-root regime. We checked the closest alternate objectives individually.

- [Bringmann et al.](https://arxiv.org/abs/1302.4216) and [Bar-On et al.](https://arxiv.org/abs/1704.02659) limit simultaneous retained states. A reusable storage position differs from the cumulative number of write requests.
- [Stumm and Walther](https://doi.org/10.1137/080742439) study storage for adjoint recomputation. [Bruno and Coffman](https://www.ee.columbia.edu/~egc/webpapers/optimal.pdf) study a probability objective on two processors. These change the state and objective.
- Sections 6 and 7 of [Paper 10](10-replay-budgets/main.pdf) already supply the finite recurrence, one-fault capacity, fixed-list comparison and unrestricted coefficient. The preceding scarce-budget error can grow on the scale of the answer when the cap is proportional to the square root of work.

**Contribution under review.** A continuous inverse, shifted finite comparison and exact order of contact with the plateau for a known horizon, at least two possible interruptions and a cap on every started save. We found no exact match for this combination in the reviewed sources. The fixed-list comparison cannot show dominance over every published adaptive scheme. The [eight upstream summaries](11-critical-checkpoints/inputs.json) supply measurements of storage duration. They cannot validate a worst-case operational guarantee.

## 12. How Much Failure Telemetry Does a Quorum Need?

### Pass one on threshold probabilities and population assumptions

Queries covered sharp event-count bounds, k-out-of-n reliability, finite exchangeable Bernoulli laws, correlations, pairwise independence, extension to larger populations and hypergeometric subpanels.

- [Gao and Prékopa, 2002](https://files.ele-math.com/articles/mia-05-35.pdf) and [Prékopa et al.](https://rutcor.rutgers.edu/Prekopa/pdf/04.pdf) develop event bounds using moments and aggregation. [Zaigraev and Kaniovski, 2010](https://serguei.kaniovski.wifo.ac.at/fileadmin/pdf/kn_reliability.pdf) give sharp bounds for exchangeable Bernoulli totals from correlations. This is extensive prior work on partial identification.
- [Ramachandra and Natarajan](https://arxiv.org/abs/2006.00516), §4.1, analyze identical marginals under pairwise independence. The direct seven-site maximum of 350 per million lies in this established setting. We added an explicit comparison with seven voters embedded in a larger exchangeable fleet. Each endpoint must be realizable under the larger fleet's moments.
- The restriction to a mixture of conditionally independent failures forces the mixing variance to zero in the paper's pairwise example. The reversal between three and seven voters requires the wider finite model. Individual policy extrema cannot be subtracted as though a single law attained both.

### Pass two on approximation, monitoring design and the large-fleet limit

Queries used moment matching, best weighted polynomial approximation, conformal sums of elementary vectors, minimax histogram partitions, variance remainders, small-variance extrema and finite exchangeability. Additional full-text searches compared the population-size calculation to pairwise bounds and Jensen-gap results.

- [Wu and Yang](https://doi.org/10.1214/17-AOS1665) relate moment matching to polynomial approximation. Their [Gaussian mixture paper](https://www.stat.yale.edu/~yw562/preprints/GM.pdf) also gives a moment-matching duality. [Müller and Regensburger](https://doi.org/10.3389/fgene.2016.00090) discuss conformal decompositions. The local divided-difference representation uses these established ideas.
- [Guha, Koudas and Shim](https://cs.emory.edu/~cheung/Courses/584/Syllabus/papers/Histogram/2001-Guha-Histograms.pdf) study histogram construction. Dynamic programming on contiguous partitions is established. The cost used here is the largest policy disagreement among pairs of histories retaining the same local counters and mean.
- [Liao and Berg](https://doi.org/10.1080/00031305.2017.1419145) give the second-order remainder behind variance bounds on the Jensen gap. For fixed panel size the paper subtracts the independent hypergeometric reference, then constructs integer three-point laws attaining the limiting constants. [The extension data](12-quorum-risk/extension.csv) distinguish exact small-population maxima from feasible large-population examples.

**Contribution under review.** The common-mean envelope, exact low-mean layout optimization for a workload of panel payoffs, parity cutoff, surviving-total calculation and sharp fixed-panel expansion are presented as applications and refinements of existing methods. We found no source in this search with the full design and observation model. Some pieces may also follow from existing general moment theory. The counter minimum applies to the restricted local-counter class. A direct query counter can be much cheaper. The [491 cloud impact groups](12-quorum-risk/footprint.csv) record geographic mentions. They do not provide a time sample of down sites.

## Reproducibility

Run [verify-sixth.py](verify-sixth.py) in the full mathematics collection. The standard-library suites check the two papers against their recorded inputs. Each paper has an optional separate check against the upstream source snapshot. Both articles and this comparison are AI-assisted working materials pending review.
