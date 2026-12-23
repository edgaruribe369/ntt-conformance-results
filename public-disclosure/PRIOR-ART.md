# Where each claim begins and what could displace it

Edgar Uribe · Working literature map · 22 December 2026

These are targeted literature checks with a cutoff of 22 December 2026. The search covered publicly indexed articles, author manuscripts and preprints, using overlapping terminology from information theory, coding theory, statistical decision theory and quantitative information flow. The selection records the closest results located and reasons to compare them. It cannot certify priority, completeness or acceptance. Early preprints can change. Each paper carries its own references.

## 1. Strongest mathematical submission candidate

### The Cost of a Public Layout, Sections 8–17

**Question.** Fix a uniform binary source of Hamming length b = 2^m − 1. Each public label is within one flip of the source. Give the designer just one label beyond the size of a perfect partition. How much information must be revealed to reduce mean distance by δ below b/(b+1)?

**Established context.** [Agmon et al.](https://arxiv.org/abs/2103.02646) analyze convergence behavior near rate-distortion support transitions. [Agmon](https://arxiv.org/abs/2206.11369) studies changes of optimal channels through bifurcations. [Pathegama and Barg](https://arxiv.org/abs/2308.11009) study when applying noise to a code makes its distribution uniform or nearly uniform. [Krotov](https://arxiv.org/abs/2212.03644) treats multifold perfect coverings. These references make broad claims of discovering support transitions, Fourier smoothing or perfect coverage untenable.

**Geometric neighbors.** [Östergård and Pottonen](https://arxiv.org/abs/0806.2513) discuss completing related codes in work on length 15. [Boruchovsky, Etzion and Roth](https://arxiv.org/abs/2405.00258) classify families attaining a covering bound. The phrase “nearly perfect” has a technical meaning there. Our hypothesis instead specifies one extra center at a perfect-code length. The deletion proof may have independently known equivalents in coding or graph domination.

**Narrow claim to evaluate.** The main candidate is the combination of a deletion lemma, a three-variable exact optimization for the capped channel and a matching asymptotic coefficient over every allowed menu. At b = 7 the excess above four bits divided by δ^(4/3) tends to 3·6^(1/3)/ln 2. Small numerical checks at fixed transfer mass cannot certify this global statement. Sections 9–12 supply the argument. The admissible δ interval is at most 2^(−b) and the expansion fixes b. This is a local structural result.

**Priority test.** Look for a constrained reproduction alphabet result with one additional reproduction point, a radius-one support requirement, a separate mean constraint and the same local coefficient. Recheck equivalent formulations in Hamming graph domination, fractional exact covers, partially redundant coverings, constrained rate-distortion and entropy projections near a face. A prior deletion lemma would require attribution and would leave the information calculation to be compared separately.

## 2. Most general information-theory question

### Privacy Across Two Disclosures, Sections 3–13

**Established context.** [Equitz and Cover](https://isl.stanford.edu/~cover/papers/transIT/0269equi.pdf) ask when descriptions can be successively refined. [Liao et al.](https://arxiv.org/abs/1806.00063) optimize privacy with hard feasibility constraints. [Girgis et al.](https://arxiv.org/abs/2005.11651) consider levels of local differential privacy and randomness. [Andersson et al.](https://proceedings.mlr.press/v267/andersson25a.html) treat multiple release with differential privacy. [Taylor, Vippathalla and Coon](https://arxiv.org/abs/2601.21859) study adaptive sequential release and joint observation with expected distortion or mutual information as utility.

**Narrow claim to evaluate.** The policy must issue two distinct labels from the same radius-r ball. The first and joint information objectives have an exact common parametrization by the posterior mass of one inner ball. Classical Chernoff information gives the equal-penalty value once the parametrization is known. The substantive step is the weighted intersection comparison and its matching channel. Independent-word additivity includes correlated choices across words under the per-word constraints.

**Priority test.** An exact region for distinct binary reproductions with the same hard radius at both times could subsume the paper even if written as a constrained description problem. Compare hard-radius successive disclosure, two-description coding, anti-repetition channels, list reconstruction and weighted Hamming intersections. A result giving only the largest unweighted intersection addresses an endpoint.

**Magnitude.** At seven bits and radius three the compromise costs about 0.004526 bits above each separate optimum. Requiring a second distinct label costs much more than balancing the two criteria. The examples do not establish a large privacy gain in an application.

## 3. Most accessible security teaching case

### What the Proof Leaves Public, Sections 4, 7–9 and 11–17

**Established context.** The simulation definition and graph-isomorphism example come from [Goldwasser, Micali and Rackoff](https://mit6875.github.io/FA23HANDOUTS/GMR-zero-knowledge.pdf) and [Goldreich, Micali and Wigderson](https://www.math.ias.edu/~avi/PUBLICATIONS/MYPAPERS/GMW91/GMW91.pdf). [Raginsky](https://maxim.ece.illinois.edu/pubs/raginsky_ISIT11.pdf) connects channels with the comparison of experiments. [Liao et al., Theorem 3](https://arxiv.org/pdf/1806.00063) covers the unpriced feasible-set problem through the total variation specialization. These are credited starting points.

**Adjacent optimizations.** [Rassouli and Gündüz](https://arxiv.org/abs/1801.02505) give an average total variation approach. [Reed and Reiter](https://arxiv.org/abs/2108.01753) optimize padded object sizes under overhead limits. [Kawamoto, Chatzikokolakis and Palamidessi](https://staff.aist.go.jp/yusuke.kawamoto/papers/LMCS2017.pdf) analyze information flow under composition, including shared inputs. [Boneh et al.](https://people.eecs.berkeley.edu/~henrycg/files/academic/papers/proofs-secret-proceedings.pdf) study proving claims on secret-shared data. Our ideal share example assumes honest behavior.

**Narrow claims to evaluate.** First, balancing an incidence relation permits an exact two-constraint price calculation for worst-case statistical simulation. Second, the tagged-label model permits one online simulator to achieve the minimax total variation radius at every deterministic horizon. The correction for independent labels is a classical occupancy count. Equality between identification advantage and simulation radius is specific to the stated family.

**Priority test.** Compare these claims with deficiency from a constant experiment, statistical radius, fractional covers with costs, sequential random partitions, Bayesian vulnerability, optimal causal coupling and repeated symmetric channels. A result for arbitrary random deterministic questions may imply the fixed-horizon identity. Check separately whether its optimizing laws are prefix consistent. A better simulator does not change what the actual observer learns.

## Checks for the expanded results

### A threshold for fractional covers

[Etzion and Vardy, Section III](https://doi.org/10.1109/18.335887) and the background in [Mogilnykh and Solov'eva](https://arxiv.org/abs/1912.09089) document the perfect-code intersection and switching geometry. [Amireddy et al., Theorem 2.2.1](https://arxiv.org/abs/2411.07374) supply the polynomial distance bound for group-valued functions. Paper II gives a direct face proof of the needed specialization. Our candidate result concerns arbitrary nonintegral cover weights, the exact threshold K + 2^((b−1)/2), and the optimal information rate on a threshold menu. An earlier fractional-cover result could narrow the contribution to the rate calculation. The integral switch and polynomial distance bound are established mathematics.

### Coupling the visits

[Bertschinger et al.](https://doi.org/10.3390/e16042161) consider information from multiple variables with fixed pairwise marginals. Conditioning two marginals on a common input and varying the coupling is an established idea. The two-visit experiment instead imposes an explicit hard radius and forbids identical representatives. It compares to an entropy-maximizing distinct coupling with both one-visit channels held fixed. The capacity identity uses ordinary finite-channel symmetry. The measured 20.9% reduction is a result of the indicated image transformation and comparison, with no claim of universal dominance.

### One simulator across all horizons

[Chen et al.](https://jmlr.org/papers/volume17/16-185/16-185.pdf) study informativity. [Katona](https://real.mtak.hu/21125/) treats separating sets. [Bartlett et al.](https://proceedings.mlr.press/v30/Bartlett13.html) study prediction across horizons under logarithmic loss. [Völlering](https://arxiv.org/abs/1608.01511) studies agreement couplings for fixed processes. [Federgruen and Groenevelt](https://business.columbia.edu/faculty/research/greedy-procedure-resource-allocation-problems-necessary-and-sufficient-conditions) give context for marginal allocation. The narrower candidate is a finite test of simultaneous total-variation centers for symmetric partition experiments and the resulting complete subset classification. Test this against work on consistency of statistical experiments with a common ideal process. It allows the simulator to choose labels. Externally supplied labels are a different question.

### Applied scope

The serializer is a constructed test format. Its byte lengths are actual encodings of generated records. A fixed private bitmap is the relevant counterbaseline and substantially limits the practical incentive for random padding here. The controls in both applied studies are essential. A design preference based solely on the optimized objective could overlook a simpler format or a different information measure.
