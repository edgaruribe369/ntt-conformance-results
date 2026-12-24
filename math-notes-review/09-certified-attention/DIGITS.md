# Digits retrieval experiment

## What is measured

The reference classifier gives each of 1,500 digit images weight $\exp(-\|q-x\|^2/\tau)$ on its own class, sums these weights by class and predicts the largest sum. Dividing by the total weight would leave the winner unchanged. This is a softmax classifier with one-hot values. We ask how many pages a reader needs to certify the full winner exactly. The study counts logical accesses, with an explicit byte model. It measures neither wall time nor energy.

E. Alpaydin and C. Kaynak (1998), [Optical Recognition of Handwritten Digits](https://doi.org/10.24432/C50P49), UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Scikit-learn 1.6.1](https://scikit-learn.org/1.6/modules/generated/sklearn.datasets.load_digits.html) distributes a copy of the 1,797-record test portion. Each example contains 64 integer pixel counts in the range 0 through 16 and a class from 0 through 9. We split this copy in file order, grouped reference records and computed derived prediction and workload summaries. The logged data contain no raw images. No endorsement by the data creators is implied.

The first 1,500 examples form the reference keys. The last 297 form held-out queries. The split is specific to this diagnostic and has no guaranteed separation by writer. It does not reproduce the original UCI train/test evaluation. Query labels enter only the correctness comparison. All four temperatures use the same reference and query sets.

## Run the checks

Use Python 3.11 or later with assertions enabled in this directory. No third-party packages are required.

```sh
python3 -B digits.py --check -v
```

This command runs five tests, checks the three saved query logs for complete coverage, feasible read counts, reference consistency and fixed-order dominance, then recomputes all 180 summaries. The logs retain derived outcomes only. To independently check the page certificates, rerun the experiment from the [exact input file](https://raw.githubusercontent.com/scikit-learn/scikit-learn/f159b78dc59f250cdde8fe391a21f0bc871960ad/sklearn/datasets/data/digits.csv.gz).

```sh
python3 -B digits.py --source /path/to/digits.csv.gz --check -v
```

The input is the [scikit-learn copy at a pinned revision](https://github.com/scikit-learn/scikit-learn/blob/f159b78dc59f250cdde8fe391a21f0bc871960ad/sklearn/datasets/data/digits.csv.gz). The script validates the decompressed content and accepts the original CSV bytes without gzip as well.

| Form | SHA-256 |
|---|---|
| Pinned gzip | `09f66e6debdee2cd2b5ae59e0d6abbb73fc2b0e0185d2e1957e9ebb51e23aa22` |
| Decompressed | `6ebb3d2fee246a4e99363262ddf8a00a3c41bee6014c373ed9d9216ba7f651b8` |

In source mode the script calculates full integer squared distances, independently checks page bounds and sum identities, and verifies every certificate against a strict full-scan win. Every input contributes to exactly one page per layout and capacity. A tie or insufficient precision in the full reference stops the experiment. Omit `--check` to regenerate the summary, or all four CSVs when also using `--source`.

## Page layouts

The file names indicate the partition. Within each partition, pages are numbered in construction order. Capacity B is 4, 8, 16, 32 or 64. Temperatures are 64, 256, 1,024 and 4,096 in squared pixel units.

- [Source order](digits-source.csv) uses consecutive groups of B with a possibly shorter final page.
- [Spatial](digits-spatial.csv) recursively groups pixels without using class labels.
- [Label then spatial](digits-label.csv) forms ten groups in ascending label order and applies the spatial method inside each. It uses only labels already available for the reference keys.

For a spatial group of n records assign $k=\lceil n/B\rceil$ leaves. At each split choose the coordinate with greatest variance, breaking ties by smaller index. Its integer comparison score is n times the sum of squares minus the squared sum. Sort by that coordinate then by original record index. Give the left child $j=\lfloor k/2\rfloor$ leaves and the first $\lfloor nj/k\rfloor$ records. The right child gets the remainder. Recurse left then right until each child owns one leaf. These page sizes and their offsets follow from the sizes of the initial groups and B.

## Certificate and reading order

The exact squared distance for each key lies between the squared distance to the closest point and the farthest corner in the page's axis-aligned pixel box. Its sum over the page is the page size times the query squared norm plus the sum of key squared norms minus twice the dot product of the query and summed key vector. These are all integer computations. Page weights use the outward integer intervals in [certify.py](certify.py) with 512 fractional bits and maximum squared distance 16,384.

The order uses the largest per-class interval width within a page, largest first with ties by page index. It is computed once per query and setting.

| Rule | Page certificate | Order |
|---|---|---|
| `box` | Box bounds and class counts | Box widths |
| `fixed` | Box bounds, class counts and exact distance sum | Box widths |
| `sum` | Box bounds, class counts and exact distance sum | Sum-constrained widths |

A query starts with all summaries. At each opening the corresponding contribution to every class is replaced by the sum of weight intervals computed from true distances on that page. Stop when the largest lower bound strictly exceeds every competing upper bound. The experiment precomputes opened contributions for reproducibility and comparison. The prediction rule sees a contribution only after opening its page. At every step it can use all unopened summaries. No raw query label or full prediction is available to choose a page.

The fixed order isolates the effect of a tighter certificate. Tightening while preserving order never requires additional pages here. Changing order may destroy that comparison. With a quarter-page budget, stop by the certificate if possible. Otherwise at $\lfloor P/4\rfloor$ opened pages, choose the largest lower mass over opened records only, breaking ties by the smaller class. This intentionally simple fallback gives a stress test of compelling early answers. Its disagreement rate is specific to that fallback and can be high when a class is systematically underrepresented in an early prefix.

## Reading the results

The three logs each contain 5,940 query-setting rows. The column `query` runs from 0 to 296 within the held-out set, and `correct` compares the full decision to the observed label. The remaining columns give certified page counts, certified key counts and the forced-decision disagreement indicator for each rule. [The summary table](digits-summary.csv) contains one row per layout, capacity, temperature and rule.

- `correct`, `full_reads`, `no_reads`, `cold_larger_than_full`, `fewer_pages_vs_box`, `more_pages_vs_box`, `certified_by_cap` and `forced_disagrees` count queries. A no-read decision still uses metadata. The last field compares to the full decision on all 297 queries, including zero disagreement when a certificate is available in time.
- `quarter_cap` is the number of allowed pages for that stress test. All traffic columns refer to the uncapped exact decision. The median and empirical 95th percentile use the middle and 283rd ordered key counts respectively.
- Each payload record costs 65 bytes, one per coordinate plus the class byte. A full scan is 97,500 bytes. A box page summary costs 138 bytes, including two 64-byte corners and ten one-byte counts. The two sum rules add 64 two-byte coordinate sums and a four-byte total squared norm, giving 270 bytes per page.
- `payload_saved_pct` compares read keys to 1,500, as when metadata are already resident. `mean_cold_bytes` charges all metadata once per query, plus every fetched record. `cold_saved_pct` compares that total to a full scan. Negative savings mean more bytes. The model assumes packed records with no unused slots charged, no per-page header or alignment penalty, known group sizes, and a shared resident arithmetic table. It omits index construction, sorting, CPU work and cache effects. These choices apply throughout, even when one could omit labels on a class-pure page. A deployment should price its actual representation and memory hierarchy.

## Three decisions where the distinction matters

At capacity 32 and temperature 4,096, the label layout has 50 pages. For fixed order, mean cold traffic is 40,273 bytes, saving 58.69% relative to full scanning. The 95th percentile still takes 1,290 keys. Of 297 queries, 130 need no payload read. Reordering by tighter widths increases mean reads from 411.89 to 495.31 keys. The full classifier is correct on 251 queries. The narrower temperature 64 is correct on 282, so the byte savings cannot establish a preferred predictive model.

At capacity 4 and temperature 4,096, the fixed rule with label grouping skips 94.91% of payload on average. Its 379-page index alone costs 102,330 bytes. Charging that index per query raises mean traffic by 10.05% over a full scan.

At capacity 16 and temperature 4,096, the label-free spatial layout illustrates the opposite ordering effect. Reordering decreases mean cold bytes from 104,378 to 69,347. Forcing a quarter-budget answer under that reordered rule disagrees with the full winner on 229 of 297 cases. Early certification and a fixed deadline require separate evaluation.

