# The Cost of Moving One Renewal Window

**Edgar Uribe · Working paper · 23 December 2026**

[Read the paper](Renewal-Recourse.pdf) · [Source and bibliography](paper/main.tex) · [BibTeX](../papers/cite/Renewal-Recourse.bib) · [RIS](../papers/cite/Renewal-Recourse.ris)

One certificate moves to a new renewal window between two previously separate groups. Does anything else have to move? If a service has a strict rolling cap and each certificate should keep a uniform timing distribution, a change to one target can require many other reservations to move.

## The decision

For two groups of 100 certificates, the model gives the following optimal expected numbers of changed reservations, including the one required move.

| Slack as a fraction of window width | Expected changes |
|---|---:|
| 0% | 101.00 |
| 1% | 87.72 |
| 10% | 61.83 |
| 25% | 43.19 |
| 50% | 19.75 |
| 100% | 1.00 |

These are calculated examples. Each group initially uses its own independent phase. Neighboring windows within a group are contiguous and of equal width. All reservations are future first attempts, the revision is independent of the schedule, and capacity is one start per rolling window width. A second available start per width allows all unaffected targets to stay in this particular model. There is no production fleet dataset behind the table.

## What the paper proves

- Sections 3–4 give a single-snapshot rounding benchmark and a sharp two-window overload example.
- Sections 5–11 give the exact reassignment cost, a finite algorithm and a formula for whole groups that split or merge. One optimal policy always leaves the heavier group in place.
- Sections 12–14 construct the continuous optimum directly. Sections 15–17 show how the earlier timing relationship changes the result, even when all individual timing laws are identical.
- Sections 18–21 distinguish correcting immediate conflicts from preserving marginal distributions. At least 50% more old pairs must move than a count of immediate conflicts alone would predict when phases were independent and slack is below one.

## Calculate a planning example

From this folder, Python 3.12 with only the standard library suffices for the optimizer.

~~~python
from fractions import Fraction
from recourse import optimum, checked_plan
retained, cuts = optimum(Fraction(1, 4))
assert retained == Fraction(37, 64)
print(float(1 + 100 * (1 - retained)))  # 43.1875

# A finite model with 20 slots per phase and 5 slots of slack
print(checked_plan(20, 5))
~~~

[recourse.py](recourse.py) uses exact fractions. Use a rational string or Fraction to avoid binary floating point conversion. The discrete plan is quadratic in storage. [continuous.py](continuous.py) implements the retention probability and brackets a quantile for interior slack. Rounding a bracket endpoint may violate a marginal or a hard timing constraint.

[RFC 9773](https://www.rfc-editor.org/rfc/rfc9773.html) addresses ACME Renewal Information. The analysis concerns internal reservations. It makes no claim to implement a conforming client. Preserving distributions averages over the initial randomness. If a new draw must be uniform conditional on the entire previous schedule, keeping an exact old continuous time has probability zero. Client polling, retries, emergency renewal, tenant isolation and certificate validity must be considered separately.

## Run the checks

Run in Bash with assertions enabled. Tested with Python 3.12.16. Only the independent transportation program needs NumPy 2.3.5 and SciPy 1.17.0. It verifies primal and dual constraints with exact rational arithmetic after the numerical solve.

~~~sh
set -eo pipefail
python3 -B strata.py | cmp - static.json
python3 -B pairs.py | cmp - pairs.txt
python3 -B checks.py | cmp - results.json
python3 -B bridge_lp.py | cmp - bridge_lp.json
python3 -B polygons.py | cmp - polygons.json
python3 -B quantiles.py | cmp - quantiles.json
python3 -B dependence.py | cmp - dependence.json
python3 -B curve.py | cmp - paper/curve.tex
~~~

The [polygon test](polygons.py) integrates piecewise regions independently of the optimizer. The [dependence checks](dependence.py) use exact finite bounds and include floating-point estimates for limiting quantities. All tests run locally on constructed schedules. To rebuild the PDF, run pdflatex twice on main.tex from the paper folder with the supplied figure. The [MIT license](LICENSE) applies only to original code. Text and cited work retain separate terms.
