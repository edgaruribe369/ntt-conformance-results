# How Late Can a Certificate Warning Arrive?

[Edgar Uribe](https://github.com/edgaruribe369) · Working paper · 23 December 2026

[Paper](Replacement-Deadlines.pdf) · [LaTeX](paper/main.tex) · [BibTeX](../papers/cite/Replacement-Deadlines.bib) · [RIS](../papers/cite/Replacement-Deadlines.ris) · [Checksums](SHA256SUMS)

What is the last hour an issuer can learn which team loses its final installation window? The paper gives an exact test for specified issuance totals and a formula for interchangeable teams when a single team loses the end of its calendar.

At 2,400 certificates per minute, the hypothetical three-team exercise succeeds at hour 64 and fails at 65. The [IdenTrust report](https://bugzilla.mozilla.org/show_bug.cgi?id=2095180) motivates the rounded volume and horizon. Team sizes, deployment rates, lag and notice schedules are modeled. This is a capacity exercise with no live issuer or customer traffic. It cannot change revocation obligations.

## Try another plan

From this folder use Python 3.12. All rates in `last_notice` are **per slot**. The example uses one-hour slots.

```python
from capacity import last_notice
k = last_notice(m=3, n=5_000_000, H=120, delay=6, down=24,
                r=75_000, c=2_400 * 60)
assert k == 64
```

A result of `None` means even immediate notice fails. A result of `H` means a single issuance schedule suffices. For unequal groups, use `need` to obtain the required issuance counts for each installation calendar and `feasible` for a proposed vector at notice. Do not use the balanced search without equal demand and symmetry under group relabeling.

## Verify

```sh
python3 -B capacity.py | cmp - results.json
python3 -B check.py | cmp - checks.json
python3 -B plot.py | cmp - paper/notice.tex
python3 -B flow_check.py | cmp - flow.json
```

The first three checks use only the standard library. They cover all 121 notice hours, 332,800 comparisons to direct simulation and 28,035 symmetric parameter settings. The final check needs SciPy and solves 12 continuous flow problems independently of the deadline calculation, then compares their rounded rates with the integer answers. Floating-point results can differ slightly across solver versions.

## Terms and reproduction

The [MIT license](LICENSE) covers original test and analysis code. The paper and third-party material retain separate terms. Cite the version linked in the bibliographic record. Check local file integrity with `sha256sum -c SHA256SUMS`. To rebuild the manuscript, run `pdflatex main.tex` twice inside `paper/` with a standard TeX Live installation. PDF bytes can differ with the build environment.
