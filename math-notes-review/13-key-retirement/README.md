# The Cost of Retiring Encryption Keys on Time

**Recurring renewals and exact capacity certificates for mixed deadlines**

Edgar Uribe · Working paper 13 · 23 December 2026 · Pending author and independent review

[31-page PDF](main.pdf) · [LaTeX](main.tex) · [Model and solver](retirement.py) · [Tests](audit.py) · [Prior work](../PRIOR-WORK-7.md) · [Revision comparison](PRIOR-REVISION.md)

A wrapping-key change can leave old backups dependent on older versions. Suppose an application can publish new envelopes without rewriting the payload. How much maintenance must be reserved so the archive stays covered until the end of the contract?

**With no advance notice, a year with no outages can require the most work.** While no losses have occurred, the operator must still be able to absorb every permitted loss. When the same total allowance has been spent, later batches can sometimes be deferred.

For a uniform calendar with $N$ envelopes, capacity $c$, common renewal interval $L$ and at most $f$ service losses across the entire horizon, robust feasibility requires $N\le c(L-f)$ when the horizon includes a full window. Without notice, long-run work is $N/(L-f)$ per period. Under full disclosure it is $N/L$. At full utilization, the first $L-f-1$ epochs of certain notice leave the leading work rate unchanged. The next epoch removes the leading premium.

## New in the revised edition

Sections 11 and 12 connect three questions that matter before withdrawing a wrapping version.

- **Which decisions can use the same evidence?** A matrix of cumulative decisions on observation histories has integer vertices. A separate implementation verifies whether a recurring policy meets every included scenario.
- **When is standby service usable?** For one-time migrations with different release dates and deadlines, a 1,792-record example with one lost date requires **608 prebooked protected positions or 224 movable credits**. The pool must work on the day of the outage. Earlier activation deadlines can eliminate its advantage. When the backup service fails on the same date as ordinary service, a three-date example has a determinant of 2 and a fractional optimum that understates the required purchase.
- **Which operation should an engineer time?** [160 measurements](local_trial.csv) cover 40,960 locally generated AES-KW replacements with authenticated 4 KiB payload restores through a reopened SQLite catalog. Combined median time per 256 records was 68.351 ms with one replacement per commit and 2.905 ms with all 256 together. In the latter case the median restore phase exceeded the median migration phase. Treat this as a single-host benchmark with synthetic data.

### Compare fixed and movable service

The [mixed-deadline solver](reserves.py) expects one triple per group of records. Each triple is the first eligible date, last eligible date and count. It assumes one successful replacement suffices, every date in the window is eligible and protected capacity has no separate daily limit.

~~~python
from reserves import EXAMPLE, reserve, rescue

c = [256] * 8
proof = reserve(c, EXAMPLE, f=1)
assert sum(proof.fixed) == 608
assert proof.elastic == 224
observed = [0 if t in proof.losses else n for t, n in enumerate(c, 1)]
assert sum(rescue(observed, EXAMPLE)) == proof.elastic
print(proof.fixed_cuts, proof.elastic_cuts)
~~~

## Try the recurring policy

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
python3 -B check_revision.py
python3 -B local_trial.py --check
python3 -B reserves.py
```

The original 14 tests include an independent decision game on labeled objects, explicit schedule paths, all-prefix comparisons, outage enumeration, information thresholds, calendar repair and sampling probabilities. The study and snapshot commands check seven tables and two vector drawings against stored outputs. Remove `--check` to regenerate them. Use `tectonic main.tex` for the PDF.

Five [additional checks](check_revision.py) include 4,374 independent recurring systems, 9,072 mixed cases, restricted activation, 15,503 small matrix minors and exact gap examples. The trial check reads the recorded CSV, validates the design, reconstructs its plot and prints summaries. It requires only the standard library.

### Repeat the optional local measurement

Use a separate environment with [cryptography](https://cryptography.io/) installed. Version 50.0.2 was used in the recorded run. A fresh run creates disposable keys and local synthetic data in temporary storage. It reads no production credentials. The version conditional update and clean reopen exercise one local path. No crash, remote replica, live KMS or hardware protection is tested.

~~~sh
python3 -B local_trial.py --run > my_trial.csv
python3 -B local_trial.py --check my_trial.csv
~~~

The randomized order within each block is reproducible. Payloads, keys and measured times vary. To redraw the published plot from the recorded data use `python3 -B local_trial.py --figure`.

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

[Inputs](inputs.json) use [Google Cloud KMS quota units](https://docs.cloud.google.com/kms/quotas) and the eleven dates in the [OPM 2026 standard holiday table](https://www.opm.gov/policy-data-oversight/pay-leave/federal-holidays/?year=2026). The quota is soft and can vary. The hypothetical service allocation, commit throughput, staffing rules and outage allowance are assumptions. The local benchmark is separate from this calendar model. No cloud performance data was collected. The numerical example is reproducible for the listed dates regardless of other closures.

The recurring model requires an authorized, replaceable envelope catalog with durable commits, a complete synchronous cohort, a full new lifetime after each renewal and known current commit capacity. A frozen historical reference can invalidate that model. The output cannot establish that all backup dependencies are known, certify deletion or authorize key destruction. See [the companion restore-drill paper](../14-restore-audits/main.pdf) for clustered sampling and missing results.

[Anthropic Note 14](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) motivated separating single-operation correctness from lifetime coverage. The paper builds on the timing and budget questions in [Paper 11](../11-critical-checkpoints/main.pdf). ChatGPT assisted with mathematics, literature review, implementation and writing. No priority claim.
