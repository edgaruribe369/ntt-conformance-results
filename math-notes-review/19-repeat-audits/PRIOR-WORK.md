# Two prior-work checks for repeated restore audits

**Working paper 19 · 23 December 2026.** The question is how to allocate repeated checks of a fixed list of objects to minimize the largest probability that every report is clean despite failures. Object identities remain stable. Which identities fail may change. The failure history is fixed before the inspector draws the schedule, or its distribution is independent of the inspector's draws.

[Paper 14](../14-restore-audits/README.md) already treats a single drill, archive opening charges, a cap on checks per archive, and randomization over feasible depth profiles. It also shows why missing reports matter. The repeated calculations here require complete observations. A one-date worst-case bound cannot simply be squared when the protocol coordinates its two samples.

## Pass 1 · Look for the same operational decision

The first search used successive sampling, rotating panels, coordinated overlap, repeated cluster survey costs, zero acceptance, two-stage detection, and survey site establishment costs.

- **Closest operational precedent.** [Kolenikov and Angeles (2011), *Cost efficiency of repeated cluster surveys*](https://www150.statcan.gc.ca/n1/pub/12-001-x/2011001/article/11449-eng.pdf) compare independent surveys, revisiting the same clusters with new within-cluster samples, and following the same units. Their design criteria include the precision of estimates of change and level under cost constraints. The choice between reopening archives and revisiting individual objects has a clear precedent. Here even the optimal estimate of a change in the mean could leave the probability of missing every failure unspecified.
- **Who gets sampled again?** [Patterson (1950)](https://academic.oup.com/jrsssb/article/12/2/241/7026614) develops partial replacement on successive occasions. [Matei and Skinner (2009)](https://doi.org/10.1016/j.jspi.2009.02.012) optimize expected overlap by controlled selection with prescribed inclusion probabilities. [Grafström and Matei (2018)](https://www150.statcan.gc.ca/n1/pub/12-001-x/2018002/article/54953-eng.htm) treat positive and negative coordination for spatially balanced samples. Reusing units, rotating units, and optimizing their overlap are established design choices.
- **What does observing zero failures mean?** [Cameron and Baldock (1998)](https://pubmed.ncbi.nlm.nih.gov/9541948/) analyze finite two-stage detection surveys and least-cost allocations. [Hund, Bedrick and Pagano (2015)](https://doi.org/10.1371/journal.pone.0129564) study how models of clustering affect lot quality assurance. [Newman et al. (2022)](https://doi.org/10.1016/j.ecolmodel.2022.110117) account for the cost of establishing sites when maximizing expected sites with detections. These supply related detection and cost calculations. The repeated audit prices the joint event of zero detections over a specified set of possible changes.
- **Two samples can mean different things.** In [NIST/SEMATECH's account of double acceptance sampling](https://itl.nist.gov/div898/handbook/pmc/section2/pmc24.htm), an inconclusive initial sample can trigger a second sample from the same lot. A repeat audit may instead check a different state of the same inventory after an entirely clean first date.

### A small test that separates the objectives

Take four objects with exactly two failures and two checks per date. Allow any turnover. Let $j$ count repeated checks and $h$ count persistent failures. Conditional on $j$, draw uniformly from the ordered sample pairs with that intersection. Both dates are clean precisely when each sample is its date's unique good pair. This requires $j=h$. There are respectively 6, 24 and 6 possible ordered sample pairs at $j=0,1,2$. Thus the worst risk for probabilities $(q_0,q_1,q_2)$ is $\max(q_0/6,q_1/24,q_2/6)$.

| Rule | Probabilities for 0, 1, 2 repeated units | Expected overlap | Worst chance of two clean reports |
| --- | --- | ---: | ---: |
| Repeat exactly one | 0, 1, 0 | 1 | 1/24 |
| Repeat both or neither equally often | 1/2, 0, 1/2 | 1 | 1/12 |
| Draw independently | 1/6, 2/3, 1/6 | 1 | 1/36 |

Every row gives the same marginal inclusion probabilities and expected overlap. The largest risk differs by a factor of three. The example explains why an implementation must preserve the full overlap lottery. It can be checked with the three columns of [overlap.py](overlap.py) at $N=4$, $K=n=2$.

## Pass 2 · Remove the archive vocabulary and search for equivalent mathematics

The second search used mobile-target search games, inspection games, fixed-size subset intersections, discrete truncated moments, setup-time scheduling, and bicriteria linear programming.

- **Closest mathematical precedent.** [Infusino, Kuna, Lebowitz and Speer, §2, Theorem 2.2](https://arxiv.org/pdf/1504.02989#page=6) characterize moment realizability on a finite integer grid by testing polynomials with distinct grid roots and the appropriate sign. Translating a consecutive grid to start at zero brings the persistence problem into that setting when the grid is long enough. The paper handles shorter support separately. [Prékopa (1990)](https://doi.org/10.1287/opre.38.2.227) gives sharp probability bounds using binomial moments and linear programming. The discrete moment cone and its extremal polynomial tests are established tools.
- **Subset symmetry.** [Delsarte (1973)](https://users.wpi.edu/~martin/RESEARCH/philips.pdf) develops the Johnson scheme for constant-size subsets and its use in design theory. [Kalinka (2013)](https://arxiv.org/abs/1305.0717) treats intersection distributions for independent draws. Classifying a pair by its intersection size and using hypergeometric weights are classical steps.
- **Movement and information.** [Hohzaki, Iida and Komiya (2002)](https://orsj.org/wp-content/or-archives50/pdf/e_mag/Vol.45_01_093.pdf) consider energy- and speed-constrained target motion with divisible search effort. [Lidbetter (2013)](https://doi.org/10.1137/120893938) studies the cost of locating all hidden objects. [Von Stengel](https://arxiv.org/abs/1412.0129) studies strategic violations and inspection timing. If failures can move in response to revealed samples, a different information model is needed. A bound on persistent identities alone does not establish independence from the audit draws.
- **Calendars and tradeoffs.** [Jansen et al. (2022)](https://doi.org/10.1007/s10107-021-01694-3) study scheduling with setup times, including splittable jobs. An archive can be treated as work divided across dates, each active date paying the opening charge. The audit adds integer checks and per-archive caps. [Aneja and Nair (1979)](https://doi.org/10.1287/mnsc.25.1.73) give a bicriteria linear programming method for extreme points in objective space. Tracing a weighted lower envelope has a long precedent.

## What remains worth testing

The narrow research claim is the link between the **two-clean-report payoff** and moment matching through degree $\min(n,K)$ for the intersection of independently uniform failure sets. That link gives a persistence threshold and a way to convert a separating polynomial into an improved sampling lottery. The threshold applies to pooled sampling. With archive costs, the separate contribution is an implementable calendar and verifiable bounds for explicitly enumerated instances.

A lower bound on the number of persistent failures on every realization differs from an upper bound on the probability that any change occurs. The latter permits rare complete replacement. Neither quantity can be estimated from two clean reports alone. A deployment would need separate evidence of stability, validation completeness and actual setup costs.

These two searches identified overlapping methods and objectives. They do not establish priority. An earlier result giving the same two-date miss matrix, moment equivalence and constructive lottery under relabeling would narrow the contribution to its archive application and reproducible certificates.


## Additional checks for the historical screen and the retained bit

- **Inspection practice.** [NIST on skip-lot sampling](https://itl.nist.gov/div898/handbook/pmc/section2/pmc27.htm) describes switching effort after an acceptance run. [Suresh and Pradeepa Veerakumari](https://mpra.ub.uni-muenchen.de/10105/) discuss chain sampling and how prior samples affect acceptance. In this paper a paired census observes whether the failure identities changed at all. A partial clean report cannot supply that observation. [AWS Backup](https://docs.aws.amazon.com/aws-backup/latest/devguide/restore-testing.html) provides operational context for separating restore and validation.
- **Mathematics of selection.** [El-Yaniv and Wiener](https://www.jmlr.org/beta/papers/v11/el-yaniv10a.html) distinguish coverage from error on selected cases. [Sion's minimax theorem](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf) supplies a general framework. For a fixed prior window the product of the gate probability and a nonnegative affine upper bound has interval upper level sets. The contribution here is an explicit schedule at a kink and a lower law that covers plans using all the census identities.
- **Retrospective comparisons.** [Maximizing the conditional overlap in business surveys](https://www.sciencedirect.com/science/article/abs/pii/S0378375814000093) illustrates why matching units and strata matters for repeated samples. [How Valid Can Data Fusion Be?](https://doku.iab.de/discussionpapers/2006/dp1506.pdf) discusses what marginals leave unidentified under Fréchet bounds. The one-bit ranking result here is a finite certificate for the two specified pairs of strategies. It does not claim a general communication bound for comparing sets.

