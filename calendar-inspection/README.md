# Which Events Must Agree?

**Edgar Uribe · Working paper · 23 December 2026**

[Paper](Calendar-Inspection.pdf) · [LaTeX and references](paper/main.tex) · [BibTeX](../papers/cite/Calendar-Inspection.bib) · [RIS](../papers/cite/Calendar-Inspection.ris)

One planner knows the minimum time between events. Another knows how many can take place in a rolling window. Both may offer the same count with the same outer events even when no single calendar can deliver it. If the planners must agree on some interior positions, which ones reveal the conflict?

The reviewer names positions **before** the planners construct their histories. This order matters. If two complete histories are already available, they can simply be checked. When all rules can be enforced together, the joint greedy test in Section 3 answers feasibility directly.

## Results

For a known calendar, put D = r − 1 for r claimed events and let k ≥ 2 be the quota. Among impossible instances the worst minimum number of interior checks is

$$
2\lfloor D/(k+1)\rfloor-\mathbf{1}_{(k+1)\mid D}.
$$

This proves a universal two-thirds asymptotic bound at k = 2 and extends the [earlier block construction](../disruption-windows/) to arbitrary calendars. If the reviewer must choose before seeing the calendar, every interior position can become necessary. Section 5 gives the exact worst-case probability of success for random inspection.

A replay of 360 railway key-store scenarios and 220 TLS scenarios found 114 strict overestimates in the earlier comparison. In every one, a single inspection ruled out the particular maximizing claim selected by the earlier solver. **Forty still had a surviving overestimate** after allowing one optimally chosen position for each endpoint pair and count. Five per claim were enough to recover every peak here. These are modeled outcomes using public quantum experiment records. The original pass decisions did not change.

## Try the minimum solver

Can four events fit at times drawn from 0, 1, 3, 5 and 7 if they must be at least two ticks apart and at most two can occur in any five-tick window? Run this example from the project folder with Python 3.12. The solver numbers ranks from one and the proofs number them from zero.

~~~python
from solver import minimum, witness
calendar = [0, 1, 3, 5, 7]
args = calendar, 4, 2, 2, 5
marks = minimum(*args, base=1)
assert len(marks) == 1
assert witness(*args, base=1) is not None
assert witness(*args, marks=marks, base=1) is None
~~~

A return value of None from minimum means the count is jointly feasible. The empty tuple means the unmarked endpoint test already rules it out. All lengths and timestamps use integral ticks. See [solver.py](solver.py) for multiple planners and lag rules.

## Reproduction

Run from this folder in the full collection, using Bash, Python 3.12.16, NumPy 2.3.5 and a C++17 compiler. The first three tests need only the Python standard library. The remaining tests use the sibling modules in this checkout. From a clean copy, compile the batch program locally.

~~~sh
set -eo pipefail
python3 -B masks.py | cmp - masks.json
python3 -B verify.py | cmp - verify.json
python3 -B general.py | cmp - general.json
g++ -std=c++17 -O3 -Wall -Wextra allpairs.cpp -o allpairs
python3 -B check_batch.py | cmp - batch_checks.json
python3 -B high_budget.py | cmp - high_budget.json
python3 -B records.py inputs inputs/link.zip | cmp - witnesses.json
python3 -B compare.py ./allpairs inputs inputs/link.zip | cmp - bounds.json
~~~

Only the last two steps need the original data. Follow the [prior study’s input instructions](../disruption-windows/#inputs-and-attribution) to place **data_COW.txt**, **data_T12.txt** and **link.zip** in inputs. These replays use [Jiří Weiss’s railway measurements](https://doi.org/10.5281/zenodo.15873852) and the [Delft timestamps by Pompili, Delle Donne et al.](https://doi.org/10.4121/16912522.v1), both credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original files stay outside the project. Processing uses held normalized rates, relative timestamps and hypothetical loads. The [local TLS sizes](../refresh-capacity/extension/offer.csv) come from an earlier measurement. Source digests are checked by the earlier study's parsers.

- [witnesses.json](witnesses.json) contains the selected claims only. The first and last positions index eligible candidates from zero. Marks are one-based within the claim. A peak difference between the selected claim and the true optimum establishes its impossibility.
- [bounds.json](bounds.json) reports all-pair scores by inspection budget beginning at zero. The four cases still above the exact peak at budget three continue to twelve. Once a score equals the exact peak it stays equal. Cases omitted from the strict lists already agree at budget zero in the [prior results](../disruption-windows/results.json). Divide by scale for normalized rate-seconds or milliseconds. Gap and width use seconds for rail and microseconds for TLS.
- [verify.py](verify.py), [general.py](general.py) and [check_batch.py](check_batch.py) use explicit enumeration on small calendars. [high_budget.py](high_budget.py) checks a closed-form family through budget twelve. [masks.py](masks.py) tests sharpness.

Rebuild the paper with two passes of pdflatex on main.tex in the paper folder. The [MIT license](LICENSE) covers original code only. The preprint and third-party material retain separate terms.
