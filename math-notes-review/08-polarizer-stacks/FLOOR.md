# Maximizing the lowest power of a single stack

Run `python3 -B floor.py --check -v` in this directory with `stacks.py` present. Six tests and a CSV comparison use only the Python 3.10+ standard library. Use `python3 -B floor.py --write-csv` to regenerate `floor.csv`. The calculations and comparisons use ordinary floating point. Small apparent differences at machine precision are numerical residuals. The checker allows a relative discrepancy of $2\times10^{-9}$ or an absolute discrepancy of $2\times10^{-12}$ for numeric fields.

## Two bounds

Write $f(u)=-2\log\cos u$ on $|u|<\pi/2$. The $n$ nonnegative gaps sum to $A$. The fixed input and analyzer have errors $e_0=e_n=0$. Internal errors have radii $\delta_i$. Require $x_i+d_i<\pi/2$ where $d_i=\delta_{i-1}+\delta_i$. A single realized stack has angular loss $\sum_i f(x_i+e_i-e_{i-1})$ and normalized power $\eta^{n-1}$ times the exponential of minus that loss. Convexity in the errors puts a maximum loss at a corner of the box.

Take the corner $e_i=(-1)^{i-1}\delta_i$ and its opposite. Their gap perturbations are $z_i=(-1)^{i-1}d_i$ and $-z_i$. Define

$$
L_{\pm}(x)=\sum_i f(x_i\pm z_i),\qquad
D(p)=\min_x\{pL_+(x)+(1-p)L_-(x)\}.
$$

For every $p\in[0,1]$, $D(p)$ bounds the best achievable worst loss from below. Thus $\eta^{n-1}\exp[-D(p)]$ bounds the optimal power floor from above. The weight $p$ is a mathematical device for comparing two possible realizations. An unequal weighting generally gives a nonzero mean error and does not represent the centered model in the main study.

For fixed $p$ the slope of gap $i$ is

$$
2p\tan(x_i+z_i)+2(1-p)\tan(x_i-z_i).
$$

It increases strictly. The program inverts it at a common multiplier $\lambda$, clipping negative gaps to zero. For $u=\tan z_i$ and $h=2p-1$, the interior solution uses

$$
\tan x_i=\frac{\lambda-2hu}{1+u^2+\sqrt{[\lambda u+h(1-u^2)]^2+4p(1-p)(1+u^2)^2}}.
$$

Bisection in $\lambda$ enforces the sum. When one pattern has zero weight, the search admits limiting gap endpoints and takes account of possible infinite loss for the unused pattern. The infimum of affine functions of $p$ is concave. At interior weights its derivative is $L_+(x)-L_-(x)$ evaluated at the unique minimizing gaps. A second bisection locates balance or uses an endpoint maximizer. The implementation then evaluates all possible corner choices by the two-state recursion in `stacks.py`. Tests independently enumerate all corners in all 34 rows.

## Why the two patterns suffice for homogeneous tolerances

Here is a direct argument for the ideal rank-one model. Assume the rotation is positive, the gap domain is feasible, and all interior radii are the same $\delta>0$. The zero-tolerance case is ordinary equal spacing. Indices below start at one.

**The switch condition.** At any gaps where $L_+=L_-$, write

$$
m_i=\tfrac12[f(x_i+z_i)+f(x_i-z_i)],\quad
r_i=\tfrac12[f(x_i+z_i)-f(x_i-z_i)],\quad
S_j=\sum_{i\le j} r_i .
$$

Here $S_n=0$. Write a corner as $e_j=q_j(-1)^{j-1}\delta$ for signs $q_j$, with the conventions $q_0=q_1$ and $q_n=q_{n-1}$. If $q_{i-1}=q_i$, the loss at gap $i$ is $m_i+q_i r_i$. If the two signs differ, the actual errors on either side coincide, so the loss is $f(x_i)$. Sum the terms $r_i(q_{i-1}+q_i)/2$ by parts. The corner loss minus $\sum_i m_i$ equals

$$
\sum_{i:q_{i-1}\ne q_i}\left[
\frac{q_{i-1}-q_i}{2}(S_{i-1}+S_i)-(m_i-f(x_i))\right].
$$

Thus both constant choices of $q$ attain the worst loss if and only if

$$
|S_{i-1}+S_i|\le m_i-f(x_i) \quad (2\le i\le n-1).
$$

Necessity follows by taking a single switch of either sign.

**A useful comparison.** Set $R_d(x)=[f(x+d)-f(x-d)]/2$ and $H_d(x)=[f(x+d)+f(x-d)]/2-f(x)$. At an edge gap $a$ and an interior gap $b$, the inequality

$$
|2R_\delta(a)-R_{2\delta}(b)|\le H_{2\delta}(b)
$$

is equivalent to $b-\delta\le a\le b+\delta$. Indeed it places the increment $f(a+\delta)-f(a-\delta)$ between $f(b)-f(b-2\delta)$ and $f(b+2\delta)-f(b)$. These increments have the same length, and strict convexity orders them by their starting points. Also, two optimal gaps with perturbations of the same sign and radii $\delta,2\delta$ must differ by at most $\delta$. Otherwise both arguments in the weighted slope of the larger gap exceed their counterparts at the smaller gap. This contradicts equal marginal slopes, including the one-sided condition at a zero gap.

**Even $n$.** At $p=1/2$, all edge gaps equal $a$ and all interior gaps equal $b$. Reflection exchanges patterns, so their losses balance. For $n=2$ there is no interior test. Otherwise $S_{i-1}+S_i=2R_\delta(a)-R_{2\delta}(b)$ throughout the interior. The preceding comparison applies since the signs are immaterial at equal weights.

**Odd $n=2l+1$.** First take a balanced interior weight. There are two edge gaps $a$ with positive perturbation, $l$ negative interior gaps $b$, and $l-1$ positive interior gaps $c$. This follows from strict convexity and symmetry within each type. Put $E=R_\delta(a)$, $B=R_{2\delta}(b)$, $C=R_{2\delta}(c)$. Use $C=0$ if $l=1$. Balance gives $2E=lB-(l-1)C$. For $l=1$ the only switch coefficient is $2E-B=0$, so the claim follows directly.

For $l\ge2$, $|a-c|\le\delta$ by the slope comparison. Also $|a-b|\le\delta$. To see this, if $b\ge c$ then $a\le b+\delta$ and $2E\ge B$ by balance and monotonicity of $R_{2\delta}$. This gives $2E\ge f(b)-f(b-2\delta)$ and hence $a\ge b-\delta$. When $b<c$, we have $a\ge b-\delta$ and $2E\le B\le f(b+2\delta)-f(b)$, giving the other side.

At $i=2j$ the switch coefficient is $(l+1-2j)(B-C)$ for $1\le j\le l$. Its magnitude is at most $(l-1)|B-C|=|2E-B|\le H_{2\delta}(b)$. At $i=2j+1$ with $1\le j<l$ it is $(l-2j)(B-C)$, whose magnitude is at most $l|B-C|=|2E-C|\le H_{2\delta}(c)$. This proves every switch inequality.

**Existence of balance for odd $n$.** As $p$ approaches zero, the optimizer converges to the unique minimizer of $L_-$ on the closure, allowing infinite values for singular arguments. This follows by compactness, lower semicontinuity and comparison with each strictly feasible vector. A saturated upper endpoint there makes $L_+$ infinite. Otherwise the minimizing gaps are $x_i=\max(0,v+z_i)$ with $v$ chosen for the sum. Then $c\ge b$ when $c$ occurs. If $b>0$, then $a=b+3\delta$ and the increment comparison gives $2E>B$. If $b=0$, the positive total rotation gives $2E+(l-1)C>0$. Thus $L_+>L_-$ near zero. As $p$ approaches one, saturation would make $L_-$ infinite. Otherwise $x_i=\max(0,v-z_i)$, so $b\ge c$ and $b>0$. If $a>0$ then $b=a+3\delta$, giving $2E<B$. For $a=0$ this inequality also holds. Hence $L_+<L_-$ near one. Continuity of the interior optimizer gives balance. The switch criterion now proves that the minimizing gaps at balance attain the two-pattern bound. This analytical argument does not certify the rounded decimal values.

## Numerical examples and the limit of the method

The CSV covers 90° rotations at $n=2,\ldots,12$, $\eta=0.98$ and uniform radii 1°, 5° and 10°, plus the heterogeneous sequence 20°, 20°, 2°, 2°, 2° at $\eta=0.995$. The `geometric_opt_floor` is the lowest individual power at the design optimizing the centered geometric mean. The `candidate_floor` is the corresponding value at the new gaps. The better of these feasible values gives `lower`. The two-pattern value gives `upper`. Column `bound_gap` reports the nonnegative part of their difference to suppress negative roundoff. Column `gain_pp` reports percentage points over the geometric design's floor. Column `candidate_robust_geo` reevaluates the centered geometric mean.

At three gaps and 10°, the new candidate raises the power floor from 0.305735 to 0.315548. The heterogeneous case raises it from 0.245728 to 0.267520. In these 34 cases the maximum absolute discrepancy between the numerical bounds is below $10^{-14}$.

The two global patterns can miss the worst corner with uneven tolerances. A separate test uses 20°, 20°, 0°, 20°, 20° at $\eta=0.995$. The fixed middle axis splits the stack into two identical three-gap sections. Global alternation reverses the local signs in the second section. Its candidate gives a floor of 0.096442 and an upper bound of 0.119549. Instead repeat the same local alternating pattern in each section, and likewise for its opposite. For each weight, averaging the two gap vectors decreases or preserves this convex symmetric objective and gives 45° to each section. The resulting repeated design and revised upper bound agree numerically at 0.118510. This smaller upper bound remains valid if the middle tolerance is 0.1° because zero error remains allowed there. The original two-pattern upper bound at 0.1° is 0.119213. These stress tests are in `test_two_blocks_need_different_patterns`, separate from the 34 CSV cases.
