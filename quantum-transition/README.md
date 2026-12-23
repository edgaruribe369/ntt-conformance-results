# How Much Key Material Must a Link Hold?

[Edgar Uribe](https://github.com/edgaruribe369) · Working paper · 23 December 2026

[Paper](Quantum-Reserve.pdf) · [LaTeX](paper/main.tex) · [BibTeX](../papers/cite/Quantum-Reserve.bib) · [RIS](../papers/cite/Quantum-Reserve.ris) · [Checksums](SHA256SUMS)

How can an organization evaluate key supply on a dedicated quantum key distribution link while migrating ordinary TLS connections to post-quantum cryptography? Sections 1–4 separate key agreement, peer authentication, record protection and delivery of usable keys. Sections 5–11 address reserve planning with incomplete reporting. Sections 12–14 apply it to public data.

**Worked decision.** At 15 dB and 95% modeled load, preserving ordered summaries of four out of seven blocks lowers the sufficient reserve from 1,142 to 391 modeled 256-bit units. A device produces the same amount of key material in both calculations. The difference comes from what a planner can certify.

## Algorithms and checks

- [reserve.py](reserve.py) computes the reserve and a reference dynamic program. [fast_cost.py](fast_cost.py) recovers an optimal reporting plan in O(n + k log(k+1)) operations and O(k) extra space for n observations and k blocks.
- [cover_check.py](cover_check.py) independently verifies the 108 unit-price optima by enumerating covers of the conflicting pairs. The reference and tree solvers also check variable prices.
- [benchmark.json](benchmark.json) gives every timing sample. Both solvers return a plan. The tree took 12% longer on 216 short laboratory-derived cases and ran 53.7 times as fast on a synthetic 1,024-block stress case in one local environment. These are computation times for choosing reports.

## Replay

See [the measurement guide](REPLAY.md) for the pinned [Horgan et al. dataset](https://zenodo.org/records/21792844) and assumptions. Only the 315 rates and their attenuation settings come from measurements. Slot duration, file-order timing, demand and cost are assumptions. No secret keys are used. With the baseline CSV in the current folder, run the following offline checks using Python 3.12.

```sh
data=characterisation_perturbation_baseline.csv
QKD_BASELINE_CSV="$data" python3 -B -m unittest -v
python3 -B reserve.py --csv "$data" | cmp - results.json
python3 -B cover_check.py --csv "$data" | cmp - cover.json
python3 -B benchmark.py --csv "$data"
```

The final command prints a fresh timing record. Wall times will vary. Without the dataset, `python3 -B -m unittest -v` still runs the offline suite and skips the CSV-dependent test.

## Terms and reproduction

The [MIT license](LICENSE) covers original test and analysis code. The paper and third-party material retain separate terms. Cite the version linked in the bibliographic record. Check local file integrity with `sha256sum -c SHA256SUMS`. To rebuild the manuscript, run `pdflatex main.tex` twice inside `paper/` with a standard TeX Live installation. PDF bytes can differ with the build environment.
