# How much uncertainty in the join can a rollout decision tolerate?

Edgar Uribe · Two-hop measurement sensitivity · 22 December 2026

A dashboard joins front-hop and back-hop observations to decide how many requests met a hybrid key-exchange policy on both hops. If a few back-hop records might belong to different requests, is the decision still supported?

In the synthetic examples each hop reports 950 hybrid requests out of 1,000. The rollout requires 930 requests with hybrid exchange on both hops. When the apparent count is 950, a budget of 41 possibly reassigned rows still guarantees 930. At 42 the lower bound falls to 929. When the apparent count is 900, even 59 possibly reassigned rows cannot lift it to 930. These limits are conditional on the assumptions below.

## Try it

Run from this folder with Python 3.10 or newer. The calculator needs no network, external packages, keys or request identifiers.

~~~sh
python3 -B -m pqaudit.linkage tests/aligned.csv --required 930 --max-moved 41
python3 -B -m pqaudit.linkage tests/aligned.csv --required 930 --max-moved 42
python3 -B -m pqaudit.linkage tests/separated.csv --required 930 --max-moved 59
python3 -B -m pqaudit.linkage tests/strata.csv --required 930 --max-moved 1000
python3 -B -m unittest -v tests.test_linkage
~~~

| Table | Maximum reassigned rows | Possible count meeting both hops | Decision |
| --- | ---: | ---: | --- |
| Aligned | 41 | 930–950 | Meets |
| Aligned | 42 | 929–950 | Unresolved |
| Separated | 59 | 900–929 | Below |
| Separated | 60 | 900–930 | Unresolved |
| Separated into trusted groups | 1,000 | 900–900 | Below |

The last example splits the separated table into two trusted groups of 500 requests. In each, one hop has hybrid coverage for every request. No internal rematching can change the joint total. If records can move between groups, combine those groups before applying this calculation.

## Assumptions and input

Each CSV row represents a disjoint group of requests, called a stratum. A cell such as HX counts requests tentatively labeled hybrid on the front hop and classical on the back hop. H means confirmed hybrid under the chosen policy, X means confirmed classical, and U means unresolved. Use the exact headers in [aligned.csv](tests/aligned.csv). Include all nine counts even when zero. A missing observation can be U only if the request itself is represented.

Both hops must cover the same complete request roster once each. The input must be a tentative one-to-one pairing. The true pairing must be obtainable by permuting back-hop assignments within the supplied strata. The movement budget counts rows whose assignment changes across the whole cohort. Swapping two assignments consumes two rows. An identity-preserving permutation costs zero. Confirmed labels must be correct.

Use a budget justified by independent reconciliation. For example, if 970 out of 1,000 assignments are known correct and the remaining 30 are unverified, a budget of 30 is conservative. Without a credible limit, use the full request count. Do not turn a sampled error rate directly into a guaranteed budget. The input cannot verify its own completeness or membership. The calculation excludes dropped requests, fan-out, duplicated assignments, unbounded label errors and incompatible sampling. The interval treats all unresolved labels independently as either class and allows all within-group permutations subject only to the budget. Stronger constraints may narrow it.

The output uses request counts. MEETS requires the lower bound to reach the threshold. BELOW requires the upper bound to miss it. Otherwise the decision is UNRESOLVED. The first_ambiguous_budget is the smallest budget allowing opposite decisions, zero if unresolved already and null if no permitted reassignment can produce ambiguity. It expresses sensitivity, without estimating actual errors.

## Why these limits are sharp

For a lower bound, assign every U to the classical class. Within each stratum i, let Aᵢ and Bᵢ be the hybrid counts on the two hops, Nᵢ the size and Jᵢ the original intersection. For the upper bound, recompute those quantities with every U assigned to the hybrid class. With k rows potentially reassigned, the endpoints are

~~~text
lower = max( sum_i max(0, A_i + B_i - N_i), sum_i J_i - floor(k/2) )
upper = min( sum_i min(A_i, B_i),           sum_i J_i + floor(k/2) )
~~~

For fixed labels the margins constrain the overlap by ordinary set counting. Losing one joint hybrid requires a front-hybrid row to lose a hybrid back label and another row to gain it. Thus each unit of net change needs at least two moved rows. Exchanging the back labels of one HH and one XX decreases the overlap by one. Repeating with disjoint pairs exhausts exactly the gap to the lower margin bound. Pairing HX with XH instead increases the overlap up to the upper margin bound. Apply these exchanges across strata until the total budget or available pairs run out. Unknowns can only increase the overlap as their labels move from classical to hybrid. At the original pairing, completing unresolved rows individually fills every intermediate count. The two endpoint constructions cover the remaining counts.

These are deterministic bounds on this model. They are neither confidence intervals nor a claim to a new mathematical theorem. The contribution under test is the decision threshold expressed in reassigned rows.

## Independent finite check

The tests enumerate concrete labels and literal row permutations, without using the formulas as their oracle. The grid includes one stratum with one to four requests, plus two strata of size two. Across 13,941 observed assignments, 1,860,112 combinations of label completions and permutations were evaluated. All 340,479 threshold and budget comparisons matched, including the full set of attainable counts and the earliest ambiguity budget. The five tests also cover the decision edges, unknowns and malformed inputs. No live service or external system was tested.
