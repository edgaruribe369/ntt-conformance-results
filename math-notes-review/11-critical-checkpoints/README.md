# The Critical Write Budget for Checkpoint Recovery

Edgar Uribe · Working paper 11 · 23 December 2026 · Pending author and independent review

[21-page PDF](main.pdf) · [LaTeX](main.tex) · [Prior work](../PRIOR-WORK-6.md) · [Paper 10](../10-replay-budgets/main.pdf) · [Note 162](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md)

How many times should a scheduler be allowed to start a checkpoint? For three hours of work, two interruptions, 12-second saves and 133-second protected restarts, 28 attempts need 1,277 seconds of slack. **29 attempts need 1,258 seconds.** A 15-second save raises the requirement to 35 attempts for a 21-minute target. At 24 seconds even unlimited attempts fail this target.

## Run a decision

Use Python 3.11 or later without optimization from this directory. Only the standard library is needed.

```sh
python3 -B plan.py 10800 12 2 29 133 1260
python3 -B audit.py
python3 -B test_plan.py
python3 -B study.py --check
```

[plan.py](plan.py) takes work, save time, remaining interruptions, available attempts, protected restart time and slack beyond work. It reports the minimum feasible cap up to the supplied quota, the repeated fixed-list cost and the unrestricted optimum. Recompute after each state change. A failure in computation leaves the credit available. Any started write spends one credit.

The first action computes 428 seconds before requesting a save. Try these continuations after a successful write and a last-slot write failure respectively.

```sh
python3 -B plan.py 10372 12 2 28 133 1248
python3 -B plan.py 10800 12 1 28 133 687
```

Both leave two seconds of margin. The model assumes a durable state survives incomplete writes, synchronous saves, equal slots, no interruptions in recovery and a known work horizon. No cloud commands are issued.

## Reproduction

[checkpoint.py](checkpoint.py) implements integer recurrences and the analytic branches. [audit.py](audit.py) checks an independent slot-level model, fixed lists, all execution paths on a small grid and finite bounds. [test_plan.py](test_plan.py) verifies the admission and both continuations. Run [study.py](study.py) without `--check` to rewrite the outputs. Rebuild the PDF with `tectonic main.tex`.

| File | Contents |
| --- | --- |
| [enclosures.csv](enclosures.csv) | 464 points. Divide integer bounds by one million. Blanks mark cases with only a certified interval. |
| [contact.csv](contact.csv) | 18 checks near saturation |
| [profiles.csv](profiles.csv) | Four paired save and load profiles |
| [scenarios.csv](scenarios.csv) | 3,636 exact decisions with two deadlines and three cost assumptions |
| [limit.tex](limit.tex), [scenario.tex](scenario.tex) | Vector figures |

## Data

[inputs.json](inputs.json) records numeric fields, paths and Git IDs from eight [MLCommons Storage v3.0 summaries](https://github.com/mlcommons/storage_results_v3.0/tree/802035fe65807570121b78b2ced45582326bb63d/closed/Azure/results). See the [upstream license](https://github.com/mlcommons/storage_results_v3.0/blob/802035fe65807570121b78b2ced45582326bb63d/LICENSE.md) and [Azure results](https://learn.microsoft.com/en-us/azure/azure-managed-lustre/mlperf-storage-v3-results). Size follows the vendor's GiB convention despite the field name ending in GB. Use [source.py](source.py) on an unmodified checkout at `802035fe65807570121b78b2ced45582326bb63d`.

```sh
python3 -B source.py /path/to/storage_results_v3.0
```

The extra 120 seconds of restart time, interruption counts, deadlines and slowdowns are scenario assumptions. Benchmark means provide scales only. ChatGPT assisted with derivation, testing, literature review and writing. Priority is unestablished.
