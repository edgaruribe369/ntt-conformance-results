## Reproduce the reserve study

The measurement source is [Horgan et al., Zenodo v2](https://zenodo.org/records/21792844), released 4 August 2026. The [baseline CSV](https://zenodo.org/records/21792844/files/characterisation_perturbation_baseline.csv?download=1) contains 315 secure-key-rate readings at three attenuator settings. The paper uses file order and one hypothetical second per row. The experiment measures the effect of ordering information on a modeled finite reserve requirement. It does not measure device availability or key-manager performance.

Use Python 3.12 with its standard library. From this directory, run the following commands.

```sh
python3 -B -m unittest -v
python3 -B reserve.py --download | cmp - results.json
```

The tests work offline. The second command downloads the reference CSV. With a local copy, use `python3 -B reserve.py --csv path/to/file.csv | cmp - results.json`. The reader checks the SHA-256 digest after converting CRLF to LF. No raw observations, key material or customer traces are distributed with the code.

[results.json](results.json) reports 54 scenarios. Each group has 105 readings. A slot supplies the integer part of the displayed rate divided by 256. Demand is the integer part of a specified percentage of the mean slot supply. Each detailed block costs one unit. Block positions start at one. The `ordered` field is the minimum full initial reserve for the file-order sequence. The `unordered` field is the sufficient reserve under all within-block permutations. The `count` and `exact_blocks` fields give one optimal set of detailed reports that restores the ordered threshold. The final field repeats the optimization at 110% of the ordered limit, rounded down.

The input is public laboratory telemetry. Service timing, consumption and grouping are assumptions. Prior work and scope are discussed in the manuscript. The algorithm requires the ordered record to be available at the reporting source.
