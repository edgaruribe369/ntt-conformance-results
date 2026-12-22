# Quantizing the score differences of a linear router

Edgar Uribe

Let $W$ have $n$ rows and $d$ columns. Subtracting the same vector $c$ from all rows subtracts the scalar $c^T h$ from every score on input $h$. This preserves rankings and the softmax renormalized over the chosen rows in exact arithmetic. This observation motivates minimizing squared error after removing the mean error of each column.

For a column $w$ and integer codes $q_i$ from $0$ to $L=2^b-1$, choose a fixed positive step $s$ with $\max w-\min w\le Ls$. Define $P=I-\mathbf1\mathbf1^T/n$. The target is

$$
C(q)=\|P(w-sq)\|_2^2
=\frac1n\sum_{i<j}\big[(w_i-w_j)-s(q_i-q_j)\big]^2.
$$

The identity follows by expanding the squares. Under a fixed common step the Frobenius objective is a sum of these independent column objectives.

## Exact finite search

Normalize $x_i=(w_i-\min w)/s$, with integer parts $k_i$ and fractional parts $f_i$. For each distinct $t$ in $\{f_i\}$, try

$$q_i(t)=k_i+\mathbf1\{f_i>t\}.$$

Keep a vector of least centered error, using a fixed tie rule if necessary. There are at most $n$ trials. The strict inequality includes the all-floor vector at the greatest fraction. Identical fractions move together.

**Proof.** First allow arbitrary integer codes. A minimizer exists. Translating all codes together preserves the objective, so one may set the first code to zero. The pairwise expression then bounds every other code in any finite sublevel set.

For an unrestricted minimizer $q$ let $a$ be the mean of $q_i-x_i$. The normalized minimum is the minimum over both integer $q$ and real $a$ of

$$\sum_i(q_i-x_i-a)^2.$$

At fixed $a$ each $q_i$ must be a nearest integer to $x_i+a$. No entry can be a half-integer tie. Switching a tied entry leaves the cost unchanged at that $a$, but refitting the mean would lower it by $1/n$, a contradiction. Since one $x_i$ is zero, $a$ is not a half-integer. Translate $q$ and $a$ together by an integer so that $-1/2<a<1/2$.

Now $0\le x_i\le L$ implies every rounded code belongs to $[0,L]$, with minimum zero. Rounding $x_i+a$ up from $k_i$ occurs exactly when $f_i>1/2-a$. Replacing the threshold by the largest observed fraction no greater than it gives the same vector. Such a fraction exists because zero is present. Thus the candidate list contains a bounded minimizer of the unrestricted problem. Both minima coincide, and every optimal vector is represented up to translation. This also proves that discarding overflowing codes is unnecessary with the stated normalization.

Sorting the fractions permits an $O(n\log n)$ implementation. Start with all floors and sweep groups of equal fractions downwards. When raising a group of $m$ entries at fraction $f$, add $m$ to the sum of residuals $q_i-x_i$ and $m(1-2f)$ to their sum of squares. Subtract the squared residual sum divided by $n$ to score each cut. The reference test uses direct sums for transparency.

## Sharp bound for the fixed step

For any such column,

$$\min_q C(q)\le s^2\frac{n^2-1}{12n}.$$

Choose a threshold uniformly on $[0,1]$. For a pair with fractional gap $u=|f_i-f_j|$, the normalized residual difference has squared expectation $u(1-u)$, since the threshold separates the two fractions with probability $u$. Sort fractions in nondecreasing order and write $c_i=2i-n-1$ for one-based indices. The expected sum of squared pair errors in normalized units is

$$
\sum_i c_i f_i-n\sum_i(f_i-\bar f)^2
=\frac{\sum_i c_i^2}{4n}
-n\sum_i\left(f_i-\bar f-\frac{c_i}{2n}\right)^2
\le\frac{n^2-1}{12}.
$$

The minimum cannot exceed this expectation. Divide by $n$ and restore $s^2$. At $x_i=(i-1)/n$ every candidate has residuals spaced by $1/n$ over $n$ consecutive values, so equality holds. This is a fixed-step, single-column sharpness example. A step set by the largest observed range can impose further restrictions on the column attaining that range.

## From a storage rule to a conditional quality bound

Let $E=P(sQ-W)$. For any pair of rows $i,j$, Cauchy–Schwarz gives

$$|((sQ-W)_i-(sQ-W)_j)h|\le\sqrt{2}\,\|E\|_F\|h\|_2.$$

With six rows and 64 columns the preceding bound gives $\|E\|_F^2\le(280/9)s^2$. If the original gap between the second and third scores exceeds the contrast bound, top-two membership is preserved. For a known activation or a declared box, direct evaluation of each contrast is often tighter. A small mean squared error alone gives no automatic guarantee for near-ties, expert outputs or downstream model quality.

## Limits and checks

The choice $s=\max_j(\max_i W_{ij}-\min_i W_{ij})/L$ is the smallest step that accommodates all column ranges. It need not minimize the centered error across steps. For $w=(0,1,5)$ and $L=3$, the optimum at $s=5/3$ is $8/27$. The same codes $(0,1,3)$ at $s=12/7$ yield $2/7$, which is smaller. If every column is constant across rows, the router has zero contrasts and all-zero codes suffice with an arbitrary positive step. The zero-step formula must be bypassed.

Run `python3 -B test_contrast.py -v`. The main sweep chooses sorted columns with minimum zero, which removes permutation and translation redundancy. Each grid row below specifies the number of integer units per quantization step. Every possible bounded code tuple is tested literally against the pairwise formula.

| Rows | Largest code | Units per step | Columns | Assignments |
|---:|---:|---:|---:|---:|
| 6 | 1 | 6 | 462 | 29,568 |
| 4 | 3 | 6 | 1,330 | 340,480 |
| 6 | 3 | 2 | 462 | 1,892,352 |
| 3 | 7 | 4 | 435 | 222,720 |
| Total | | | 2,689 | 2,485,120 |

The sweep checks costs, the complete set of optima modulo translation, and the upper bound. Separate checks cover equal-spacing sharpness through ten rows, common shifts, ties, a suboptimal nearest-rounding example, the scale counterexample and invalid inputs. These are exact discrete arithmetic tests. Real-valued implementations need explicit handling of close fractions and representational error.
