# Reproducing the binary Wine experiment

The measurements are from S. Aeberhard and M. Forina (1992), [Wine](https://doi.org/10.24432/C5PC7J), UCI Machine Learning Repository, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The numerical source used here is the [CSV in scikit-learn 1.6.1](https://github.com/scikit-learn/scikit-learn/blob/f159b78dc59f250cdde8fe391a21f0bc871960ad/sklearn/datasets/data/wine_data.csv). We converted the zero-based three-class target to “class 1 versus the rest”, partitioned the rows into folds and computed an aggregate distribution of held-out hard votes. We include only those summaries. The authors of the source data do not endorse this analysis.

## Offline checks

Run `python3 -B wine.py --check` in this directory. It reads `votes.csv` and recomputes `wine.csv` using the exact stopping distributions for all observed margins. This check needs no measurement file, training package or network. The 147 rows in `votes.csv` are counts by fold, binary label and number of positive votes. Their counts sum to 178.

## Refit from the public data

Use a temporary directory or a clean checkout. Obtain the [exact original CSV](https://raw.githubusercontent.com/scikit-learn/scikit-learn/f159b78dc59f250cdde8fe391a21f0bc871960ad/sklearn/datasets/data/wine_data.csv) and run the following in this directory.

```sh
python3 -B wine.py --source wine_data.csv --check
```

The expected SHA-256 of the file after normalizing CRLF and one final newline is `10e8a802908b34f86e5da8ce962f3c806694bc98450a18f61851af59f324bede`. The check includes the preamble. The corresponding Git blob is `6c7fe81952aa6129023730ced4581b42ecd085af`. The source row ordering matters. We tested the refit with CPython 3.14. The generator uses Python's seeded sample method. An implementation change can alter the selected training subsets. The histogram comparison detects that difference.

The five folds assign successive cases within each original class to folds 0 through 4 cyclically. Tree training uses no information from the held-out cases. The full vote differs from the label on 13 cases. A policy's guarantee applies only when its margin condition holds. For each listed promise the program checks the target on every observed margin that meets it. The zero-error label refers to agreement with the full list on that domain.

`outside` counts lists below the promise. `disagreement` averages conditional disagreement with the full vote across all 178 lists. `in_promise_disagreement` restricts that average to allowed lists. `expected_label_error` uses the observed labels, and `max_disagreement` takes the maximum only across the observed lists. These fields are fractions. The tree fitting is a reproducible demonstration with one seed per fold. No accuracy tuning or future-workload forecast is intended.

Omit `--check` to regenerate the policy summary from the current histogram. With `--source` and no `--check` the program rebuilds both files.
