# Can two 95% dashboards support a 93% rollout target?

Edgar Uribe · Offline coverage study · 22 December 2026

Suppose a rollout requires hybrid key exchange on **every required hop** of at least 93 of 100 requests. Both hops report 95 hybrid requests. If their five exceptions are the same requests, 95 meet the target. If the exceptions are disjoint, only 90 do. The two percentages alone cannot settle the decision.

In [the synthetic example](example.csv), two disjoint groups of 50 requests each supply additional information. In group A all five exceptions are on the front hop. In group B all five are on the back hop. Exactly 45 requests per group satisfy both hops. The 93-request target is missed. This conclusion needs no individual request identifiers.

## Run locally

Use Python 3.10 or newer. The calculator reads only the specified CSV, requires no packages and makes no network requests.

~~~sh
python3 -B bounds.py example.csv --required 93
python3 -B -m unittest -v test_bounds
~~~

| View | Requests meeting all hops | Decision |
| --- | ---: | --- |
| Pooled | 90–95 of 100 | UNRESOLVED |
| By common group | 90 of 100 | BELOW |

The [output](result.csv) reports counts. The required value is an inclusive minimum count. For a percentage target, multiply by the cohort size and round up. MEETS requires a lower bound at or above the minimum. BELOW requires an upper bound below it. All remaining cases are UNRESOLVED.

## Preconditions

- Each row covers one required hop in one stratum. Strata are disjoint groups of requests. Each hop must cover the **same requests** in the same stratum exactly once. Equal row totals cannot prove that membership matches. Establish membership, common labels and the complete roster of required hops separately. Omission of an entire hop everywhere is undetectable from these inputs.
- Use a trusted total including unknowns. The hybrid and unknown columns count disjoint sets. The remainder must be confirmed nonhybrid. Unavailable telemetry contributes to unknown. Uncounted traffic, unaligned samples, time windows that split requests, fan-out, cache hits, optional hops and retries need a new cohort definition first.
- Count requests, not connections. One hybrid connection and one classical connection can carry 99 and one requests respectively, or the reverse. A 50% connection share then corresponds to 99% or 1% of requests. See [HTTP/2 multiplexing, RFC 9113 §5](https://www.rfc-editor.org/rfc/rfc9113.html#section-5). Review the [documented scope of inbound and origin observations](https://developers.cloudflare.com/ssl/post-quantum-cryptography/pqc-cloudflare-products/) separately.
- The demonstration uses no customer records. Review small-cell disclosure risks before sharing actual grouped reports.

## Why the limits hold

Let N denote requests in a group, k the required hops, Hᵢ the confirmed hybrid count on hop i and Uᵢ its unknown count.

- Lower count = max(0, sum of Hᵢ − (k − 1)N). At most N − Hᵢ requests can miss the requirement at hop i. Assign all unknowns to nonhybrid and spread exceptions across different requests until the cohort is covered or exceptions run out.
- Upper count = min over i of (Hᵢ + Uᵢ). Treat unknowns as hybrid and nest the possible hybrid sets, smallest inside largest.

Both extremes are achievable when no other constraints are known. Sum each bound separately over disjoint strata. A common grouping can narrow the range because it prevents assignments between groups. The bounds express logical possibilities for a fixed population. They make no independence, statistical confidence, production frequency or causal claim.

The mathematics follows established [Fréchet bounds](https://causality.cs.ucla.edu/blog/index.php/category/bounds/) and [conditional bounds in StatMatch, pp. 20–21](https://www.istat.it/wp-content/uploads/2023/12/StatMatch.pdf#page=21). The demonstration applies these to a concrete rollout decision.

## Validation

The exhaustive test enumerates observed and unobserved hybrid and classical states independently for every request and hop. It covers two hops with one to four requests and three hops with one to three requests. Across 336,208 layouts and 1,613 distinct sets of marginal counts, the exact possible joint counts match every integer in the calculated interval. Separate tests cover threshold equality, invalid inputs, the example and missing observations.

The parent study's MIT license applies to original test code.
