# What earlier work covers and what remains to review

Edgar Uribe · 23 December 2026 · Working papers 13 and 14

## Selection

The [screening register](screening-7.csv) contains the 222 numbered directories in [Anthropic's original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes), excluding its collection introduction. We compared the original paths and directory identifiers against the previous register. We screened all titles again and examined the summaries of Notes 7, 14, 15, 118, 120, 132, 166, 200, 204 and 205. This is a selection review, with deeper reading of the two selected notes. It does not independently verify all 222 papers.

The two new studies concern recovery of data by its authorized users. Both start with a working implementation. Neither investigates cryptographic hardness. Both avoid TLS and graph theory.

- [Note 14](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) states functional properties for key-wrap specifications. A successful operation assumes the relevant key is available. [Paper 13](13-key-retirement/main.pdf) asks when the backup catalog can maintain access as wrapping versions leave service. It builds on the timing and finite interruption budgets of [Paper 10](10-replay-budgets/main.pdf) and [Paper 11](11-critical-checkpoints/main.pdf).
- [Note 204](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy/README.md) asks what a limited number of reads can establish. [Paper 14](14-restore-audits/main.pdf) turns that motivation into a finite inventory inspection question. It develops a sampling design for a new observation model after [Paper 12](12-quorum-risk/main.pdf) studied ambiguity in retained failure statistics.

We used two passes per question, with a change in terminology and application domain on the second pass. Independent searches checked the closest results again. The comparisons identify overlaps and limits of the claims. Searching cannot certify priority.

## Paper 13 · The Cost of Retiring Encryption Keys on Time

### First pass through key lifecycle and storage systems

Queries included historical key dependencies, wrapping-key service periods, backup restore after rotation, immutable versions, mass rewrapping, retained replicas and throughput accounting.

- [NIST SP 800-57 Part 1 Rev. 5](https://doi.org/10.6028/NIST.SP.800-57pt1r5), §§5.3.5–6, distinguishes applying new protection and processing previously protected data. [Cloud KMS](https://docs.cloud.google.com/kms/docs/key-rotation) and [AWS KMS](https://docs.aws.amazon.com/kms/latest/developerguide/rotate-keys.html) document the fate of previous versions. Ordinary rotation alone is not a promise of migration. Our time horizon is an application contract.
- [Azure SQL](https://learn.microsoft.com/en-us/azure/azure-sql/database/transparent-data-encryption-byok-key-rotation?view=azuresql) describes historical dependencies of backups. [Amazon S3](https://docs.aws.amazon.com/AmazonS3/latest/userguide/update-sse-encryption.html) documents restrictions on encryption updates under Object Lock retention and legal holds. The proposed scheduler applies only when replacing an envelope actually changes what a restore will use. A frozen backup that cannot consult the new record falls outside the model.
- [Plutus](https://static.usenix.org/events/fast03/tech/full_papers/kallahalla/kallahalla_html/index.html) addresses deferred changes under different access semantics. [Kayem et al.](https://doi.org/10.1109/SASO.2008.57) consider resource allocation for keys and encrypted replicas. Proactive maintenance and deferral are both established.
- [Google Cloud quota units](https://docs.cloud.google.com/kms/quotas) and the [OPM 2026 standard holiday schedule](https://www.opm.gov/policy-data-oversight/pay-leave/federal-holidays/?year=2026) supply public inputs. The ten-minute reservation, 20% share, two operations per commit, 30-day lifetime and closure assumptions are scenarios. The source documents provide no measured end-to-end commit rate for this experiment.

### Second pass through recurring service, robust optimization and advance information

Queries included windows and pinwheel scheduling, bounded failed exchanges, peak information age, finite service horizons, interval demand hitting, capacity uncertainty and preview of binary supply.

- [Bar-Noy et al.](https://doi.org/10.1145/1412228.1412234) cover recurring service. [Núñez-del-Toro et al.](https://doi.org/10.1016/j.ejor.2015.12.002) analyze early renewals in multi-period services. [Datta Krupa R. et al.](https://web.iitd.ac.in/~minati/archive/HitCover.pdf), §2, give interval demand methods underlying the repair algorithm. [Bertsimas and Sim](https://doi.org/10.1287/opre.1030.0065) give a general framework for dropping the largest contributions under a cardinality budget.
- **Closest overlap.** [Bahraini et al.](https://doi.org/10.1109/TAC.2021.3096917), §IV-B, shorten exchange intervals to accommodate bounded losses. Losses may recur in successive windows. A fixed allowance for the entire archive contract can have the same worst individual window while leaving different options after actual losses. We do not claim novelty for the shortened feasibility interval.
- [Banerjee et al.](https://arxiv.org/abs/2001.05471) consider channel prediction. [Saurav and Vaze](https://arxiv.org/abs/2103.16425) address online energy under a peak-age constraint. [Jakšič and Rusjan](https://doi.org/10.15458/2335-4216.1273) study the value of advance supply information. Their objectives differ from minimizing verified completions on every compatible prefix.

**Claim for review.** The common-cohort model yields simultaneous prefix optimality, three exact finite totals and a sharp work rate at every length of certain advance notice. The threshold at capacity can be discontinuous on integer horizons of notice. We found no exact match for that combination. The proofs assume a fixed synchronized inventory and an uninterrupted prior restore mapping until replacement. Neither equal initial lifetimes nor a predictable amount of usable maintenance capacity is automatic.

## Paper 14 · What Does a Clean Restore Drill Certify?

### First pass through finite-population acceptance and cluster surveys

Searches covered zero-failure acceptance, two-stage freedom surveys, cluster lot quality assurance, sample design costs and failures concentrated within batches.

- [NCSS](https://www.ncss.com/wp-content/themes/ncss/pdf/Procedures/PASS/Acceptance_Sampling_for_Attributes_with_Zero_Nonconformities.pdf) covers the pooled finite-lot calculation. It gives the comparison in Paper 13 and a lower bound in Paper 14.
- [Cameron and Baldock](https://pubmed.ncbi.nlm.nih.gov/9541948/) and [Hund, Bedrick and Pagano](https://doi.org/10.1371/journal.pone.0129564) analyze group sampling, within-group draws and cost or clustering assumptions. The present experiment requires a budget on every realized drill and protection against every allocation of a specified number of failed items.
- [AWS Backup restore testing](https://docs.aws.amazon.com/aws-backup/latest/devguide/restore-testing.html) distinguishes restoring a recovery point and validating outcomes. [The AWS pricing example](https://aws.amazon.com/backup/pricing/) supplies a reference evaluation charge. The fixture-level validation cost, budget, number of failures and available observations are modeling inputs. None of the reported risks estimates a provider failure rate.

### Second pass through conservative audits, search games and balanced designs

Searches covered risk-limiting tests, minimax inspection, randomized search under a hard budget, uniform inclusion of subsets, missing results, partial information and exact dual witnesses.

- [Stark](https://doi.org/10.1214/08-AOAS161) illustrates calibration against unfavorable configurations. [Lidbetter](https://doi.org/10.1137/120893938) studies randomized search for multiple objects with expected search cost as an objective. Here the decision concerns a false clean report under a strict cost ceiling.
- [Block design counting](https://sites.pitt.edu/~kaveh/Chap7-MATH1050.pdf) and ordinary hypergeometric conditioning explain the equality and monotonicity arguments. Symmetry reduction, finite zero-sum duality and rational simplex calculation are established methods.

**Claim for review.** The paper combines a fixed global failure count, an archive opening charge, a per-archive cap, randomization across feasible depth profiles and a hierarchy of conditional lower bounds. The worked 5% decision is certified by two feasible probability distributions, one on plans and one on failure patterns. Allowing an unreported validation changes the observation rule. The risk is the probability of passing an inventory that fails the stated count threshold. It does not estimate the posterior probability of recovery or rule out a future outage.

## Reproduction

Run [verify-seventh.py](verify-seventh.py) in the full collection. The scripts need Python 3.11 or later and use the standard library. The figures and numerical files regenerate offline. ChatGPT assisted with the literature comparisons, mathematics, writing and tests. The articles are working papers awaiting author and independent review.
