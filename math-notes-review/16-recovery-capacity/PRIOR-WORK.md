# Prior work for Paper 16

Two targeted literature passes, 23 December 2026. These comparisons delimit the working claims. A search can miss an equivalent formulation or a more general theorem.

## Starting point

[Anthropic Note 14](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) treats formal specifications. The archive model came from [Paper 13](../13-key-retirement/main.pdf), especially its unrestricted same-day pool and expiring early opportunity. Here the protected service can be used on every date, subject to a delivery rate and a shared total. No scheduling theorem is attributed to Anthropic.

Operational checks included [AWS key rotation](https://docs.aws.amazon.com/kms/latest/developerguide/rotate-keys.html), [AWS request quotas](https://docs.aws.amazon.com/kms/latest/developerguide/requests-per-second.html) and [Vault rewrapping](https://developer.hashicorp.com/vault/tutorials/encryption-as-a-service/eaas-transit-rewrap). These illustrate different lifecycle operations. No provider throughput was inferred.

## Pass one — interval feasibility and adjustable capacity

Search themes included robust deadline scheduling, multiple arrival times, supplementary energy purchases, supply adequacy, temporal constraints and dynamic control.

- [Bansal and Pruhs](https://www.columbia.edu/~cs2035/courses/ieor8100.F16/bp.pdf) give scheduling constraints over intervals. [Mo, Chen and Qiu](https://eeqiu.people.ust.hk/wp-content/uploads/2021/09/Differentiated-Energy-Services-Multiple.pdf) study supply adequacy with multiple releases and deadlines. The fixed-profile deficit is close precedent.
- [Dechter, Meiri and Pearl](https://doi.org/10.1016/0004-3702(91)90006-6) and [Cui et al.](https://cdn.aaai.org/ojs/13723/13723-40-17241-1-2-20201228.pdf) provide background on temporal inequalities and dynamic controllability. [Bertsimas and Sim](https://doi.org/10.1287/opre.1030.0065) supply precedent for budgets of uncertainty.

These results motivated a narrower question. At each disclosure, what cumulative amount is forced by the conjunction of limited future calls and the least compatible ordinary supply?

## Pass two — price of causality, rate limits and lookahead

Search themes included causal versus oracle procurement, partial future information, peak minimization and lookahead with short deadlines.

- [Li et al.](https://arxiv.org/abs/1906.02907) already compare causal and oracle dispatch in resource procurement. Their uncertain demand signals differ from a known inventory with uncertain service.
- [Zhao, Lin and Chen](https://staff.ie.cuhk.edu.hk/~xjlin/paper/tcns17-peak-tech.pdf) study preview under job arrival uncertainty for peak minimization. Our question fixes a peak and minimizes worst total secondary calls.

The claims to check against further literature are the exact prefix projection for this model, the compressed same-day recursion and the closed-form warning threshold with two-date windows, positive nominal capacities and one loss. Neither pass establishes priority. The two computational cross-checks test the derivations independently of the literature review.

## Joint purchases in Section 9

The joint purchase extension was compared separately with two lines of work. The first search looked at investment in dedicated versus flexible capacity, including [Van Mieghem (1998)](https://www.kellogg.northwestern.edu/academics-research/research/detail/1998/investment-strategies-for-flexible-resources/). The second looked at contingent backup capacity, disruption warnings and the value of information, including [Saghafian and Van Oyen (2012)](https://doi.org/10.1080/0740817X.2012.654846). Both the underlying choice and the economic value of earlier information have established precedents.

Our restricted question fixes a known inventory, a single adversarial ordinary loss and a hard delivery rate. The point requiring further comparison is the bound on total excess beyond the final disclosure window. It reduces an adaptive purchase problem to a scalar minimization. Selecting an order statistic from the resulting objective is elementary. Extra overlapping jobs require a separate proof of feasibility. See [the three publication priorities](../PUBLICATION-PLAN.md) for the unlimited-rate version.
