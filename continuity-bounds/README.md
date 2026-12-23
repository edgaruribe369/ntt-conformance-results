# When Threshold Optima Cannot Coexist

Edgar Uribe · Applied mathematics working paper · 22 December 2026 · 13 pages

[Read the paper](paper/Threshold-Optima.pdf) · [LaTeX source](paper/main.tex) · [Check the two-threshold example](tiers.py) · [Inspect all 28 fits](weekly.json)

A report can give the right maximum at each threshold and still promise a combination that no complete history could deliver. The paper studies what can be inferred after retaining every pair of adjacent scores and dropping the links between pairs.

## Example on public data

For 310 historical German electricity weeks, the adjacent weekday tables allow at most 70 weeks with wind plus solar generation reaching 19% of consumption every day. The corresponding maximum at 20% is 60 weeks. A single reconstruction can deliver at most **127 points** when each threshold reached is worth one point per week. Each row of the table below is attainable using the same six adjacent weekday tables.

| Weeks at or above 19% | Weeks at or above 20% | Total points |
| ---: | ---: | ---: |
| 67 | 60 | 127 |
| 68 | 59 | 127 |
| 69 | 58 | 127 |
| 70 | 57 | 127 |

The actual linked weeks had counts of 28 and 20. The 19% and 20% cutoffs were selected after inspecting the data to illustrate a conflict. The reconstructed weeks are mathematical witnesses, with no claim to recover the original dates. Across all integer percentage thresholds the separate optima sum to 4,319 and the best joint total is 4,297, a gap of 22 or 0.512% of the joint optimum. This example makes no claims about actual contracts, intraday delivery or power adequacy.

## Main result

For a fixed number of rows N ≥ 2 and a positive joint optimum, the largest possible ratio of the separate sum to the joint optimum is the harmonic number H(N−1). This allows unrestricted nonnegative integer scores and measurement count, balanced adjacent tables, and any linkage at equal scores. In the opposite direction a single linkage attains every lower bound simultaneously. The paper credits earlier work on network flows, matching and harmonic constructions.

- [Flow calculations](flow.py) and [small-instance enumeration](oracle.py) check the linkage assumptions. The oracle reports the reciprocal of the paper’s ratio.
- [Sharp examples](sharp.py) realize a prescribed sequence of strictly decreasing positive rank values. For a single positive rank the construction uses two identical columns.
- [Fixed payment steps](harmonic.py) and [narrow columns](narrow.py) test the role of the score alphabet. The related [dyadic construction](dyadic.py) supplies a separate comparison.
- The [integer checker](certificate.py) verifies complete reconstructed histories against their original tables and checks a price bound on every eligible path. The archive includes four Monday certificates and all four [two-threshold witnesses](tiers.json).

## Run the checks

From this folder run the following using Python 3.12 and its standard library.

~~~sh
python3 -B -m unittest discover -v
python3 -B certificate.py
python3 -B tiers.py
python3 -B sharp.py
python3 -B oracle.py
~~~

The 22 tests cover the archived certificates, summary arithmetic and mathematical constructions. The additional 24 fits for other starting weekdays are summarized in the archive. Recreate these fits with the optional optimization step below.

## Reproduce the historical experiment

Download the [pinned daily German CSV](https://github.com/jenfly/opsd/blob/e62374961f90a1accced6d2bbca5afe7f9e05045/opsd_germany_daily.csv) as `../opsd_germany_daily.csv`. This derivative by [jenfly/opsd](https://github.com/jenfly/opsd) uses [Open Power System Data](https://data.open-power-system-data.org/time_series/). The raw file remains with its provider. The [reader](energy.py) normalizes CRLF to LF and checks SHA-256 against `729b025d984497827cb6b89048d7c2c6a551e7aa727bc47ea0b74a2d1e84675d`.

For daily totals during 2012–2017, divide Wind+Solar by Consumption, convert to percentage points and round down to bins of width 1, 2, 5 or 10. Each starting weekday uses complete nonoverlapping seven-day periods. The seven starts reuse most observations. These fits test sensitivity on one dataset.

The reference run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. In an environment containing these packages, run the following from this folder.

~~~sh
mkdir -p ../fit-results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B fit.py ../opsd_germany_daily.csv ../fit-results --all-starts
python3 -B tiers.py --generate ../fit-results/tiers.json
cmp weekly.json ../fit-results/weekly.json
~~~

The tier generator uses the archived one-point Monday tables. The fitter checks each proposed solution using the integer verifier. Different solver versions may select different optimal histories. For the paper, compile `main.tex` twice with pdfLaTeX in the `paper` directory.

The [MIT license](LICENSE) covers original test and analysis code. The paper and its LaTeX source are separate works. Cite Edgar Uribe, *When Threshold Optima Cannot Coexist*, 22 December 2026. Sections 4–8 cover the extremal constructions, and Sections 10–12 give the measurements and their limits.
