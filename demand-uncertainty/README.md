# What Can Key Meters Tell Us About Demand?

**Edgar Uribe** · Working paper · 23 December 2026

[Read the 22-page paper](Demand-Uncertainty.pdf) · [LaTeX](paper/main.tex) · [Literature comparison](LITERATURE.md) · [Industry pilot](../quantum-continuity/) · [Citation catalog](../papers/)

**The railway result replicates as a worst-case calculation.** Earlier-held T12 readings give a maximum of 1,903.222 normalized rate-seconds against 207.482 for constant demand. That is 9.173×. The rates were measured. Request volumes, peak limits and reporting times were modeled. Neither deposit supplies a complete attempted-demand log paired with independently measured usable supply.

**The strongest field observation is about replenishment.** A Cambridge store lost as many as 201 keys from a prior peak. With exact totals of inferred successful withdrawals every 64 observed intervals, the worst compatible decline changes by 30 keys when replenishment follows consumption. The difference is a sensitivity result. It cannot justify removing 30 keys from a running service.

| Cambridge model | Quantity in keys | Assumption |
| --- | ---: | --- |
| Observed inventory | 201 | Direct maximum drop from any earlier reading |
| [Fixed receipts](study.json) | 200–232 | Reorder withdrawals subject to a binary cap and 64-interval totals |
| [Delayed replenishment](feedback.json) | 202 maximum | Reorder withdrawals and move each credit with its batch trigger |
| [Two-key burst allowance](burst.json) | 209 maximum | Freeze receipts and allow two keys of excess per within-block interval over 110% of the block mean |
| [Separate supply and withdrawal meters](study.json) | 265 maximum | Both calendars uncertain, independent totals by block, receipts divisible into single keys |

The Cambridge series records inventory and traffic. Under one fixed credit per positive step, no other credits or losses, no overflow and at most one served withdrawal per gap, the changes identify 186 batches of 200 and 37,363 withdrawals. The traffic counters check event times. They cannot establish batch sizes or rejected demand. The maximum lag is three observation slots in each half of the record. Rescheduling the measured lags by batch or assuming a uniform three-slot lag both give 202.

## What the proofs cover

- Sections 2–7 give a two-pass meter consistency test, a linear worst-case scan, a minimum-capacity decision rule, a proof that every intermediate integer reserve has a witness and a two-meter extension.
- Sections 8–9 prove a linear scan for demand-triggered credits with bounded fixed delays. The worst candidate for each batch occurs at its latest feasible trigger. The model assumes binary withdrawals, a known final count and delays shorter than the batch size in slots.
- Sections 10–12 give a sharp additive bound and a separate exact construction for indivisible requests with an affine burst allowance.
- Sections 13–18 report the railway and Cambridge replays. The [slot experiment](resolution.json) keeps duration and both flow totals identical across 23 reports. The [alignment experiment](phase.json) shows why passing at one 30-second grid does not establish compliance at every offset.
- Sections 19–21 cover checks, prior work and a field protocol that could test attempted demand.

Every reserve assumes an initially full store, no expiration, disposal of overflow and simultaneous netting within a slot. It measures a finite record. If requests precede same-slot deliveries, a post-slot reserve can understate physical needs.

## Run the tests

From this directory use Python 3.12, Bash and cmp. The core code uses the standard library. The first command needs no data or network. The second downloads the six public inputs, checks pinned SHA-256 digests and performs the integrated analysis. The third checks all recorded JSON results offline. Use absolute paths for inputs outside this directory.

```sh
bash verify.sh
python3 -B study.py inputs --download > reproduced.json
cmp reproduced.json study.json
bash verify.sh inputs
```

For a manual download, preserve the original bytes including line endings. Use data_COW.txt and data_T12.txt from [Jiří Weiss on Zenodo](https://doi.org/10.5281/zenodo.15873852) and 3b_1.txt through 3b_4.txt from [Dynes et al. on Apollo](https://doi.org/10.17863/CAM.44524). Put them in inputs and run the final command. The SHA-256 values are in [meter_rail.py](meter_rail.py) and [cambridge.py](cambridge.py). Mismatches stop the replay.

An optional separate check uses NumPy 2.3.5 and SciPy 1.17.0 with HiGHS. It compares 18 resolution settings and three native widths against direct interval calculations and, where applicable, a linear program for the lower endpoint. Run with assertions enabled.

```sh
python3 -B oracle_lp.py inputs
```

The core test families enumerate 219,661 fixed-supply, 20,881 two-meter, 17,948 feedback and 4,316 burst cases. [Separate seeded checks](test_independent.py) test interval witnesses, summaries, two-meter solutions, intermediate reserves and block merges in that order. These are algorithm checks. Cases are neither independent deployments nor field trials.

## Try a four-slot example

```python
from meter import reserve_range, witness
from feedback import feedback

supply = [0, 0, 2, 0]
caps = [1] * 4
lo = [0, 0, 0, 0, 2]
hi = [0, 1, 2, 2, 2]
out = reserve_range(supply, caps, lo, hi)
assert (out["minimum"], out["maximum"]) == (1, 2)
print(witness(supply, caps, lo, hi, 1))  # cumulative withdrawals
print(feedback(lo, hi, 2, [0]))         # one batch posted at its trigger
```

## Sources and reuse

The [railway study](https://doi.org/10.1007/s11128-026-05215-z) supplies normalized rates. The [Cambridge study](https://doi.org/10.1038/s41534-019-0221-4) describes the refill policy in Figure 3b. The two linked deposits are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Derived results integrate rate samples, difference counters, infer conditional withdrawals, aggregate slots and compute model bounds. Raw files and key material are excluded.

[MIT](LICENSE) covers the original software. Cite the manuscript separately as Edgar Uribe, *What Can Key Meters Tell Us About Demand? Demand uncertainty in quantum key distribution networks*, working paper, 23 December 2026. For a fixed paper version use the repository citation catalog. The manuscript is a research draft. The test suite evaluates accounting models and cannot establish cryptographic security or a production service guarantee.

To build the PDF run pdflatex twice on main.tex from the paper directory. All figures are in the source. To check release files from this directory run `sha256sum -c SHA256SUMS`.
