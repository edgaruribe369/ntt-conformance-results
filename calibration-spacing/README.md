# When Should a Link Recalibrate?

Edgar Uribe · Working paper · 23 December 2026

[Paper](Calibration-Spacing.pdf) · [LaTeX source and references](paper/main.tex) · [Results](results.json) · [Citation](../papers/cite/Calibration-Spacing.bib)

The calculation determines how many constant settings suffice to cover all continuous paths compatible with measurements, a speed bound and a measurement error allowance. On two metropolitan branch records, a 20 ps tolerance with a 2 ps allowance and 0.1 ps/s speed bound requires 11 and 12 segments. Checking raw endpoints alone needs 6 and 9.

The inputs are separate centered propagation proxies from OPNT.h5. The operating bounds, thinning and recalibration policy are modeled. The schedule can depend on future readings. This is an offline design calculation with instantaneous changes. Its counts cannot be interpreted as performance of a live controller. Tolerances in the JSON use 1/40 ps ticks and speeds use 1/20 ps per second.

## Run the checks

The tests check envelope consistency and compare the optimized partition with all partitions on small feasible instances. The catalog covers 2,160 exhaustive and 700 seeded inputs. The measured replay checks segment witnesses and minimum tolerances for six budgets per profile. The tests use the Python standard library. The measurement replay additionally needs h5py and NumPy. The recorded environment used Python 3.12.16.

```sh
python3 -B test_spacing.py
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
