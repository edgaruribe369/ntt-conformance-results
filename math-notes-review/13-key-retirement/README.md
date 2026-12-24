# The Cost of Retiring Encryption Keys on Time

**Exact work bounds for recoverable archives under uncertain service**

Edgar Uribe · Working paper 13 · 23 December 2026 · Pending author and independent review

[23-page PDF](main.pdf) · [LaTeX](main.tex) · [Model and solver](retirement.py) · [Tests](audit.py) · [Prior work](../PRIOR-WORK-7.md)

A wrapping-key change can leave old backups dependent on older versions. Suppose an application can publish new envelopes without rewriting the payload. How much maintenance must be reserved so the archive stays covered until the end of the contract?

**With no advance notice, a year with no outages can require the most work.** While no losses have occurred, the operator must still be able to absorb every permitted loss. When the same total allowance has been spent, later batches can sometimes be deferred.

For a uniform calendar with $N$ envelopes, capacity $c$, common renewal interval $L$ and at most $f$ service losses across the entire horizon, robust feasibility requires $N\le c(L-f)$ when the horizon includes a full window. Without notice, long-run work is $N/(L-f)$ per period. Under full disclosure it is $N/L$. At full utilization, the first $L-f-1$ epochs of certain notice leave the leading work rate unchanged. The next epoch removes the leading premium.

## Try the policy

Run from this directory with Python 3.11 or later. Only the standard library is needed. The solver handles integer counts and has no access to keys or online services.

```python
from retirement import schedule, worst, verify

capacity = [10] * 120
cost, losses = worst(capacity, L=10, N=60, f=2, w=3)
assert cost == 730
plan = schedule(capacity, 10, 60, 2, 3, losses)
assert verify(plan.moves, capacity, 10, 60, losses)
print(losses, plan.critical)
assert worst(capacity, 10, 60, 2, 4)[0] == 720
```

Outage positions are one-based. The supplied history determines a simulation, with each decision seeing only the current date and the next $w$ dates. The triples in `critical` give disjoint intervals with compulsory work. The function `batches` turns volumes into cyclic ranges over the inventory. Use `guarantee` to locate the first minimum-capacity window. The `augment` function uses the separate equal-ceiling assumptions in Section 8.

## Reproduce

```sh
python3 -B audit.py
python3 -B study.py --check
python3 -B snapshot.py --check
```

The 14 tests include an independent decision game on labeled objects, explicit schedule paths, all-prefix comparisons, outage enumeration, information thresholds, calendar repair and sampling probabilities. The two data commands check seven tables and two vector drawings against stored outputs. Remove `--check` to regenerate them. Use `tectonic main.tex` for the PDF.

| Exhibit | Main question |
| --- | --- |
| [1,000 uniform examples](uniform.csv) | How much does information cost over a finite horizon? |
| [60 exact notice calculations](notice.csv) | Which lost dates attain the worst work for each notice length? |
| [960 calendar bounds](calendars.csv) | Which rolling interval limits the cohort? |
| [480 workload decisions](work.csv) | Which calendar and policy combinations are feasible? |
| [16 service repairs](staffing.csv) | How many additional positions are needed, and when? |
| [730 daily records](plans.csv) | What does the controller do on two different histories? |
| [Seven audit thresholds](audit-scale.csv) | What kinds of failed inventories could a sample rule out? |

## Data and limits

[Inputs](inputs.json) use [Google Cloud KMS quota units](https://docs.cloud.google.com/kms/quotas) and the eleven dates in the [OPM 2026 standard holiday table](https://www.opm.gov/policy-data-oversight/pay-leave/federal-holidays/?year=2026). The quota is soft and can vary. The hypothetical service allocation, commit throughput, staffing rules and outage allowance are assumptions. This is a calendar experiment without live measurements. The numerical example is reproducible for the listed dates regardless of other closures.

The model requires an authorized, replaceable envelope catalog with durable commits, a complete synchronous cohort, a full new lifetime after each renewal and known current commit capacity. A frozen historical reference can invalidate that model. The output cannot establish that all backup dependencies are known, certify deletion or authorize key destruction. See [the companion restore-drill paper](../14-restore-audits/main.pdf) for clustered sampling and missing results.

[Anthropic Note 14](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) motivated separating single-operation correctness from lifetime coverage. The paper builds on the timing and budget questions in [Paper 11](../11-critical-checkpoints/main.pdf). ChatGPT assisted with mathematics, literature review, implementation and writing. No priority claim.
