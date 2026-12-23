# Rigorous bounds for worst-case transmitted power

The 34 intervals in `rigorous.csv` enclose the globally optimal worst-case power for each specified stack size, transmission and tolerance box. They apply to nonnegative nominal gaps totaling 90 degrees with both endpoints fixed. The largest interval width is **0.000000000735890541870333**, below 7.36 × 10⁻¹⁰ in units of incident power. It occurs at eight gaps with seven one-degree tolerances and transmission 0.98. Its endpoints are 0.631232117086083931828171 and 0.631232117821974473698504.

## Reproduce

Run in the article directory with Python 3.11 or later and the standard library.

```sh
python3 -B rigorous.py --check -v
```

This tests the interval calculations, rebuilds the table in memory and compares the CSV bytes. Use `--write-csv` in place of `--check` to regenerate it. The four tests include trigonometric identities, a known optimum, exhaustive evaluation of all 12,314 endpoint sign assignments against the two-state recursion, and interval checks for every design.

The script reads only the design fields of `floor.csv`. It parses the printed nominal gaps, tolerances, transmission and weight as exact rationals. It adds the difference from 90 degrees to the last nominal gap, changing it by at most 0.00000002 degrees. All corrections and repaired gaps appear as exact decimals. The proof uses neither the proposed optimizer's stopping condition nor its reported powers. A change to its printed designs can change these intervals.

## Feasible lower bound

Write the nominal gaps in radians as $x_1,\dots,x_n$. With $e_0=e_n=0$ and $|e_i|\le t_i$, use

$$
P(x,e)=\eta^{n-1}\prod_{i=1}^{n}\cos^2(x_i+e_i-e_{i-1}).
$$

The factor accounts for the movable axes only. Set $\rho_i=t_i+t_{i-1}$ with zero endpoint tolerances. The program checks $x_i\ge 0$, $\sum x_i=\pi/2$, and $x_i+\rho_i<\pi/2$. On this entire error box, $-\log P$ is convex in the errors because $-2\log\cos u$ has second derivative $2\sec^2 u$ for $|u|<\pi/2$. A convex function on a box is bounded above by its maximum at a vertex. Hence a corner realizes the minimum power.

For each sign of the current error the program keeps the minimum product over paths ending in that sign. Each transition multiplies by the current squared cosine. All factors are positive, so performing this recursion separately with lower and upper interval endpoints encloses the true minimum. The products use exact integers with a shared denominator. The columns `candidate_lower` and `candidate_upper` enclose that feasible minimum to width at most 10⁻²⁴. Its lower bound also bounds the optimum from below.

## Global upper bound

The two alternating error patterns begin with positive and negative error, respectively, on the first movable axis. Define $z_i=(-1)^{i-1}\rho_i$. The actual gaps are $x_i+z_i$ and $x_i-z_i$. Let $P_+(x),P_-(x)$ denote the two powers and $L_\pm=-\log P_\pm$. The supplied rational weight $p$ lies in $[0,1]$.

A competing nonnegative nominal vector $y$ with the same sum and some $y_i+\rho_i\ge\pi/2$ has zero worst power. Indeed $y_i\le\pi/2$ and the allowed error difference ranges continuously from $-\rho_i$ to $\rho_i$, so an admissible error attains a right angle. For every other competitor the line segment from $x$ to $y$ stays inside the safe region. The convex function $pL_+ + (1-p)L_-$ has gradient at $x$ given by

$$
g_i=2p\tan(x_i+z_i)+2(1-p)\tan(x_i-z_i).
$$

Since both vectors have nonnegative entries summing to $A=\pi/2$, we have $g\cdot(y-x)\ge -A(\max g-\min g)$. The tangent inequality and the two admissible corners therefore give

$$
\max_e[-\log P(y,e)]
\ge \min(L_+(x),L_-(x))-A(\max g-\min g).
$$

The column `correction_upper` bounds the subtracted term $D=A(\max g-\min g)$ from above. All rows satisfy $0\le D<1$. Since $\exp(D)\le 1/(1-D)$, the global upper bound on worst-case power is

$$
\min\left(1,\frac{\max(P_+(x),P_-(x))}{1-D}\right).
$$

The script substitutes upper bounds on both powers and on $D$ before division. The stored `bound_gap` is the exact difference of the outward-rounded columns `optimum_upper` and `optimum_lower`. The argument permits a positive gap and does not assume that two alternating patterns suffice for other tolerance boxes.

## Arithmetic details

- Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ supplies bounds from successive alternating partial sums, using 36 and 37 terms for the first arctangent and 12 and 13 for the second.
- Trigonometric interval endpoints are integers with scale $10^{40}$. After reflecting a negative argument, convert degrees to a radian enclosure using the two bounds on $\pi$. For sine start at the argument and for cosine at one. Generate the next unsigned term from the term of degree $k$ by multiplying by $u^2/((k+1)(k+2))$, rounding lower endpoints down and upper endpoints up.
- The lower alternating sum uses indices 0 through 21 and the upper sum uses 0 through 22. The remaining terms decrease in magnitude for these arguments. On each subtraction the endpoint choices reverse. Division of the sine interval by a strictly positive cosine interval encloses the tangent. Reflection restores its sign.
- Products, weighted sums and the final division use integer or rational arithmetic. The largest upper gradient endpoint minus the smallest lower endpoint bounds the span. Intermediate upper bounds in the table are printed upward to 24 fractional digits. The final calculation uses the unprinted rational endpoints before outward rounding, so recomputation from displayed intermediates may give a slightly wider interval. Keep these decimal fields as text when importing them into a spreadsheet.

These are bounds for the stated idealized transmission law. They exclude uncertainty in the calibration of the error box and transmission.

