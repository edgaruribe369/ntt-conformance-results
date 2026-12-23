# How Long Can Devices Wait for Each Other?

Edgar Uribe · Working paper · 23 December 2026

[Paper](Coordinated-Holds.pdf) · [LaTeX source and references](paper/main.tex) · [Results](results.json) · [Citation](../papers/cite/Coordinated-Holds.bib)

One modeled operation needs one unused observation per stream, a 10 ms duration and at least 500 ms between starts. At a lifetime of 517 ms, flooring observations to milliseconds admits 50,551 operations. Keeping the original fractions and requiring integer starts admits 46,301. The difference reverses the decision for a hypothetical 50,000-operation target.

Four streams come from phase_lock_monitor.h5 and frequency_drift_data.h5. Only report times and node labels enter the analysis. The operating rule and capacities are modeled. The data provide neither device-ready verdicts for this task nor a measurement of entanglement throughput. The matcher assumes ordered releases and expiries or an explicit FIFO rule.

## Run the checks

The test suite compares against a direct time and tuple search on 9,075 two-stream cases and 500 seeded three-stream cases. It also checks 1,600 fixed lifetimes, 1,000 inverse targets and 300 precision cases covering 4,800 assignments. The replay cross-checks explicit times, distinct records and spacing at two lifetimes. The tests use the Python standard library. The measurement replay additionally needs h5py and NumPy. The recorded environment used Python 3.12.16.

```sh
python3 -B test_holds.py
python3 -m pip install h5py==3.16.0 numpy==2.3.5
python3 -B replay.py metro.zip --download > reproduced.json
cmp reproduced.json results.json
```

If you have the archive already, replace `metro.zip` with its path and omit `--download`. The optional download retrieves only the public data file if missing. The loader verifies its size and SHA-256 before reading. Build the paper with a TeX Live installation including Latin Modern and the AMS packages.

```sh
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

## Source and terms

A. Stolk et al., [4TU.ResearchData, version 1](https://doi.org/10.4121/983e4771-1d12-457f-a98e-fab3a2959288.v1), 2024. See the [experimental article](https://doi.org/10.1126/sciadv.adp6442). The source data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Derived tables apply the transformations and modeled assumptions described above and in the paper. The original archive is not bundled.

The [MIT license](LICENSE) applies only to original Python code. The paper and third-party material remain separate.
