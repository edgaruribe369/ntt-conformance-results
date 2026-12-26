# Finite two-label experiments

Edgar Uribe

Run `sh run_finite.sh` from this directory to test and regenerate both
tables using local Python and NumPy. The tests run first. The script
then replaces `sums.csv` and `contrast.csv`. The inputs are mathematical
models. There are no laboratory observations or downloaded inputs.

For a ratio R and label probability w, the biases are
r₁ = c / √[n(w+(1−w)R²)] and r₂ = Rr₁. In `sums.csv`, w = 1/2.
D is the optimized common-size distance and q is one maximizing size.
The separate column allows a different size in every label row, giving
an upper bound for D. Every scaled distance is
n[D−erf(c/√8)] / [c φ(c/2)], with φ the standard normal density.

In `contrast.csv`, A has w = 1/2 and R = 3. B has w = 4/5 and
R = √(13/3). Their normalized squared radii are (1/5,9/5) and
(3/5,13/5). Both have second moment 1 and fourth moment 41/25.
The gap is A minus B. Each length uses c = 1/5, so the physical
bias amplitudes vary with n.

## Computation

Conditional on k first labels, the two fair signed sums x,y are
independent shifted binomials with lengths k and n−k. Rank cells by

    x atanh(r₁) + y atanh(r₂) + [k log(1−r₁²) + (n−k) log(1−r₂²)] / 2.

This score is the true log likelihood. Even for rational R, ranking by
x + R y can group cells having different likelihoods. Select cells down
to fair mass q, taking a fractional last cell if necessary. The slope
of the resulting advantage on that interval is exp(score)−1. The code
sweeps the downward slope jumps of the binomially weighted mean of the
row curves, checking the signs of the two one-sided derivatives.
It also sums positive advantages independently within each row.
Only slope changes near the optimum need to be stored. A bracket is
expanded until the derivative signs enclose the optimum. The fair and
biased masses above the retained score band use conditional binomial
tails.

## Checks and precision

`check_finite.py` uses exhaustive integer products of all label and sign
words for small rational biases. A second calculation uses complete
two-dimensional binomial tables and bisection. A third repeats larger
cases with wider tails. The comparisons apply to both distances and
use an absolute tolerance of 2 × 10⁻¹³. Optimizing q can be nonunique.

The default trim retains each binomial count out to at least 5.2√m
from its mean for m trials, or the support boundary. Conditional sign
counts cover both fair and biased means. Each excluded probability is
therefore at most ε = 2 exp(−2 × 5.2²) by Hoeffding's inequality.
On a retained label row, let f and b be the removed fair and biased
masses. Both are at most 2ε. The code divides the retained masses of
both laws by 1−f, because it multiplies normalized fair masses by
the original likelihood. In exact arithmetic, putting a trimmed list
of size q back in the full experiment costs at most f/(1−f) in
advantage. Conversely a full list of size q loses at most b in power
upon restriction and fits the common trimmed size min(1,q+2ε)
since q/(1−f) ≤ q+f whenever q ≤ 1−f. The resulting decrease of
advantage is at most 4ε. Removing and renormalizing label rows costs
at most a further ε since untrimmed advantages lie in [0,1].
These bounds concern the distance only and do not bound floating-point
rounding. Results use NumPy long double and are numerical checks,
without interval certification. Last digits can depend on the platform.
