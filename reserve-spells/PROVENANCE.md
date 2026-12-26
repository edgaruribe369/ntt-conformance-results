# Source records and transformations

Jiří Weiss, *Performance Assessment of Fiber-Optic Railway Infrastructure QKD Testbed by Upper Bounded Deviation Method*, Zenodo, 13 July 2025, [10.5281/zenodo.15873852](https://doi.org/10.5281/zenodo.15873852), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The associated [testbed paper](https://doi.org/10.1007/s11128-026-05215-z) describes the experimental setting. This project distributes computed summaries and selections. It omits the original files.

| File | Native readings | Required SHA-256 |
|---|---:|---|
| [data_COW.txt](https://zenodo.org/records/15873852/files/data_COW.txt?download=1) | 16,555 | 88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac |
| [data_T12.txt](https://zenodo.org/records/15873852/files/data_T12.txt?download=1) | 11,050 | d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8 |

Keep original line endings. Do not count records by newline count alone. The input fields are UTC timestamps and normalized rates, spanning January 24 to February 13, 2023. No key material or operator inventory is needed.

[Replay](replay.py) floors each rate times 1,000, subtracts 950, multiplies by whole seconds until the next report and clips the new balance to [0, 1200000]. Start full. This uses the same modeled balance as the earlier [inventory study](https://github.com/edgaruribe369/ntt-conformance-results/tree/92a6f6be2339f4bf460f8980d61dd54b9bc7dd76/inventory-gaps). Each entire time series forms one horizon. For verification the report at time t with balance x at least q supplies a closed interval centered on t, radius (x−q)/950 seconds, clipped to the horizon. The verifier relies on the continuity and slope assumptions in the paper. It has no extra trusted first or last balance.

In plans.json each series has three rows with q equal to 120000, 600000 or 960000. Eligible reports have x at least q. Index arrays refer to the eligible list starting at zero. Duration fields use 950 ticks per second, while batch labels use floor(Unix seconds / 300). The following fields describe the four optimizations.

- `indices` uses the fixed UTC grouping and the full-data UTC duration target `utc`.
- `utc_at_common` uses the fixed grouping with the full-data movable target `any_phase`.
- `unknown` uses an arbitrary single five-minute loss plus one isolated report loss at the common target.
- `isolated` uses two individual losses at the common target.

The fixed grouping also loses one batch and one isolated report. All budgets are upper limits. Fields `utc_plan_worst` and `isolated_plan_worst` evaluate those common-target plans under movable loss. Fields `no_loss` and `two_loss` concern the complete eligible list.

The same row order applies to additions.json, which augments `utc_at_common` without removing its records. In phases.json each triple gives a left-open, right-closed phase range in seconds and the corresponding maximum duration in ticks. Phase zero is represented by 300. The `failed_width` value is measured in seconds of phase, not ticks of stock history.
