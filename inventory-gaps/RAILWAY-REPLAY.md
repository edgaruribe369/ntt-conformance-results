# Timestamp retention on two railway QKD rate histories

## Public inputs

Jiří Weiss, *Performance Assessment of Fiber-Optic Railway Infrastructure QKD Testbed by Upper Bounded Deviation Method*, Zenodo, 13 July 2025. DOI [10.5281/zenodo.15873852](https://doi.org/10.5281/zenodo.15873852). The [deposit metadata](https://zenodo.org/api/records/15873852) identify the files and license them under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The associated [testbed paper](https://doi.org/10.1007/s11128-026-05215-z) supplies experimental context. The raw files are not bundled.

| Filename | Native rows | SHA-256 |
|---|---:|---|
| [data_COW.txt](https://zenodo.org/records/15873852/files/data_COW.txt?download=1) | 16,555 | 88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac |
| [data_T12.txt](https://zenodo.org/records/15873852/files/data_T12.txt?download=1) | 11,050 | d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8 |

Both cover January 24 to February 13, 2023 UTC. They contain native timestamps and measured normalized rates. They do not contain inventory or attempted withdrawal data.

## Exact transformation

Use a grid only at the measured timestamps. Express rate and stock in thousandths of a normalized rate unit and of a normalized rate-second, respectively. Let r_i denote the floor of a reading multiplied by 1,000. Let d=950 and C=1,200,000. Start the stock model at C at the first timestamp. For an elapsed time of h_i seconds until the next timestamp, apply the earlier rate and simultaneous netting. Set x_(i+1) to min(C, max(0, x_i + h_i (min(r_i, 2d) − d))).

The 1.9 rate-unit supply ceiling is part of the model. None of the recorded rates exceed it. All modeled stocks satisfy rise and fall caps h_i d. The inventory discards overflow and floors unmet demand at zero stock. Credits, withdrawal rate, cap, rounding and effective within-gap rates are all model assumptions. The replay does not infer the testbed's inventory or service outcomes.

Partition each route from its first native timestamp into disjoint consecutive groups of 64 transition intervals, sharing the end sample at adjoining group boundaries. Omit a final incomplete group. A group belongs to the first reporting half if its starting index is less than the integer half of that route's interval count. Report both halves as chronological strata, with identical parameters. For each group let D0 be the fully retained model's drawdown and set the target to min(C, D0 + 120,000). To qualify, the retained timestamps must certify that every completion at the original native timestamps has drawdown at most this target under the same transition caps. The target depends on a full-interval model trace. This is a retrospective archive-sizing comparison.

The optimizer selects anchors by dynamic programming, tracking the greatest possible previous stock and number of samples used. A smaller preceding high and no greater count dominate another prefix ending at the same anchor. A summary for each gap combines minimum possible level, maximum possible level and local drawdown. Exact cross-gap drawdown follows because different gaps have independently completable interiors once their shared observed anchor values are fixed. Counts include both endpoints of each group in all methods. The totals sum per-block report budgets, with a shared boundary counted in each adjoining block.

For k reports including endpoints, the equal-index baseline chooses index floor(i × 64 / (k − 1)) for grid points i = 0 through k − 1. The wall-clock baseline specifies k targets at uniformly spaced times including both endpoints, snaps each interior target to the nearest allowed timestamp, breaks ties toward the earlier timestamp, and constrains the search so all indices increase and room remains for later points. Each baseline tries all k in order starting at 2 and reports the first k that certifies the bound.

Run python3 -B railway_dropout.py /absolute/path/to/public/railway/files and compare its output to railway_dropout.json using cmp. Pass `--csv-output path.csv` to write a new per-block CSV. Original code is MIT. The upstream data retain their stated license.

## Other relevant sources

- [ITU-T Y.3827 (04/2025)](https://www.itu.int/rec/T-REC-Y.3827-202504-I/en) specifies measurement structure and processes for QKD network QoS parameters. [ITU-T Y.3804 (04/2025)](https://www.itu.int/epublications/publication/itu-t-y-3804-2025-04-quantum-key-distribution-networks-control-and-management) describes network control, management and key lifecycle. [ETSI GS QKD 018 V1.1.1 §5.2](https://www.etsi.org/deliver/etsi_gs/QKD/001_099/018/01.01.01_60/gs_qkd018v010101p.pdf) describes network status and key-resource inventories. None establishes the transition caps used in this model.
- McShane, *Extension of range of functions* (1934), [DOI](https://doi.org/10.1090/S0002-9904-1934-05978-0). Classical Lipschitz extensions establish extremal envelopes. The asymmetric, capacity-clipped envelopes in the present model follow from the path constraints.
- Magdon-Ismail, Atiya, Pratap and Abu-Mostafa, *On the maximum drawdown of a Brownian motion* (2004), [paper](https://home.work.caltech.edu/pub/Magdon-Ismail2004drawdown.pdf). Stochastic drawdown results supply complementary context. The current bounds quantify all trajectories satisfying caps and sparse observations. They use no model of sampling probabilities.
- Imai and Iri, *Computational-geometric methods for polygonal approximations of a curve* (1986), [DOI](https://doi.org/10.1016/S0734-189X(86)80027-5). Work on retaining subsequences of observed vertices under shape constraints is relevant. The reporting objective in this study is a certificate about peak-to-later-trough drop across all feasible paths, including peaks and troughs in different gaps.
- [Previous prospects note](https://github.com/edgaruribe369/ntt-conformance-results/blob/f9736cb530d8a08029133de966d9391ec7eb3b23/quantum-transition/prospects/PROSPECTS.md) treats isolated one-tick Cambridge holes. [What Can Key Meters Tell Us About Demand?](https://github.com/edgaruribe369/ntt-conformance-results/tree/f9736cb530d8a08029133de966d9391ec7eb3b23/demand-uncertainty) varies timing of missing request and supply events between block totals. It does not compute minimum retained stock samples for a bounded drawdown.
- The Cambridge raw inventory was unavailable during this check. The [public Apollo record](https://doi.org/10.17863/CAM.44524) names the file and the [bitstream record](https://api.repository.cam.ac.uk/server/api/core/bitstreams/9208c14b-6391-4129-af6c-0f6a866b5495) confirmed the archived length 2,128,638 bytes and published MD5. The content server returned an internal read/write error. No Cambridge replay result is claimed.
