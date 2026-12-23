# Reproduce the reserve study

Use Python 3.12 and the standard library. Run the commands in this directory. Only the first command needs network access. All seven original files are public under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and are identified by author, DOI and SHA-256 in [inputs.json](inputs.json). The loader refuses changed input bytes. It downloads missing files to the folder you name.

```sh
python3 -B field.py inputs --download
base=inputs/characterisation_perturbation_baseline.csv
QKD_BASELINE_CSV="$base" python3 -B -m unittest -v
python3 -B work_counts.py --csv "$base" | cmp - work_counts.json
python3 -B control.py inputs | cmp - cambridge.json
python3 -B field_benchmark.py inputs --checks check-local.json
cmp check-local.json field_checks.json
python3 -B paired.py | cmp - paper/paired.tex
```

The all-data test run includes 14 test groups. For an offline quick start without the measurements, run `python3 -B -m unittest -v` and expect two skips. To include experimental extensions, follow the [prospect guide](prospects/PROSPECTS.md).

## Time a fresh run

```sh
python3 -B field_benchmark.py inputs --checks check-local.json --timing times-local.json
python3 -B scan_ablation.py --csv "$base" > scan-local.json
python3 -B control.py inputs --stress > stress-local.json
```

Keep timing output separate. The [archived main comparison](field_times.json) uses 12 repetitions per batch. Blocks and inputs are ready before the timed calls. Each method scans the blocks and returns a plan. Position and immediate predecessor are balanced across four methods. The figure uses raw paired wall times. The table divides marginal medians. The [scan experiment](scan_ablation.json) independently rotates four methods for 16 repeats on the original batch. [Work counts](work_counts.json) are instrumented separately. The stress comparison alternates the two methods for 12 repeats.

| Solver | What it measures |
| --- | --- |
| `reserve.choose` | Original suffix dynamic program with plan links |
| `fast_cost.choose_fast` | Original segment tree with plan recovery |
| `scan_ablation.choose_fused` | Original suffix recurrence with both summaries computed together |
| `adaptive.choose_adaptive` | Single scan with dominated states removed and an exact tree fallback |

## Interpret the field files

- [Horgan et al., IrelandQCI D4.2](https://doi.org/10.5281/zenodo.21792844) supplied the original baseline and three full laboratory attenuation sweeps. The additional 41,452 rates are grouped in file order. We use one modeled second per sweep row with demand at 95% or 99% of mean bps rounded down. The 25-sample supplementary file overlaps the production sweep and is excluded.
- [Weiss](https://doi.org/10.5281/zenodo.15873852) supplied 27,605 timestamped, normalized rates from the [railway testbed study](https://doi.org/10.1007/s11128-026-05215-z). Earlier readings are held through the next timestamp in the main test. Multiply the deficit by the gap in seconds. Units are one billionth of a normalized rate-second. Demand is 0.95, 0.99 or 1.00 in normalized rate units. No absolute rate is inferred.
- [Dynes et al.](https://doi.org/10.17863/CAM.44524) supplied the [Cambridge network](https://doi.org/10.1038/s41534-019-0221-4) Fig. 3b data. We use 73,394 observed counts, yielding 73,393 changes in count units. A decline is positive. No customer demand or raw production is deduced from these differences.

All six additional files use 8, 64 and 256 increments per block including a short tail, the ordered bound and its 110% floor, and either unit price or (3j + 1) mod 7 for zero-based block j. For each scenario [field_checks.json](field_checks.json) stores its parameters, block count, reserve limit, coarse upper bound, optimum and maximum frontier width through fallback. The original 216 jobs retain their previous order. The seven batches reuse the same records for multiple parameter choices.

## Original 315-row baseline

The measurement source is [Horgan et al., Zenodo v2](https://zenodo.org/records/21792844), released 4 August 2026. The [baseline CSV](https://zenodo.org/records/21792844/files/characterisation_perturbation_baseline.csv?download=1) contains 315 secure-key-rate readings at three attenuator settings. The paper uses file order and one hypothetical second per row. The experiment measures the effect of ordering information on a modeled finite reserve requirement. It does not measure device availability or key-manager performance.

Use Python 3.12 with its standard library. From this directory, run the following commands.

```sh
python3 -B -m unittest -v
python3 -B reserve.py --download | cmp - results.json
```

The offline subset works without the reference file. The second command downloads the reference CSV. With a local copy, use `python3 -B reserve.py --csv path/to/file.csv | cmp - results.json`. The reader checks the SHA-256 digest after converting CRLF to LF. No raw observations, key material or customer traces are distributed with the code.

[results.json](results.json) reports 54 scenarios. Each group has 105 readings. A slot supplies the integer part of the displayed rate divided by 256. Demand is the integer part of a specified percentage of the mean slot supply. Each detailed block costs one unit. Block positions start at one. The `ordered` field is the minimum full initial reserve for the file-order sequence. The `unordered` field is the sufficient reserve under all within-block permutations. The `count` and `exact_blocks` fields give one optimal set of detailed reports that restores the ordered threshold. The final field repeats the optimization at 110% of the ordered limit, rounded down.

The input is public laboratory telemetry. Service timing, consumption and grouping are assumptions. Prior work and scope are discussed in the manuscript. The algorithm requires the ordered record to be available at the reporting source.
