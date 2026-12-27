# Exact pentagon certificate

Write x=2φ/π, with x nonnegative and sum x=1. Rotation allows x₀ to be a largest coordinate. The full argument checks the closed box 0≤ε≤ε₅, where ε₅=2(3+√5)/25, and each phase simplex. The cover may include ε values a few grid units above ε₅. Only the result on [0,ε₅] is needed.

## Theorem

For the scalar erasure objective on the five-cycle, the exact gain for all \(0\le\epsilon\le1\) is the maximum of the uniform gain \(W=5\sqrt{1-\epsilon\sin^2(\pi/10)}\) and the path gain \(P=\sqrt{24}\). The switch occurs at \(\epsilon_5=2(3+\sqrt5)/25\). For positive \(\epsilon\), only the winning construction is optimal up to rotation, except both are optimal at the switch. At \(\epsilon=0\), maximizing amplitudes are flat and any phase profile attains the same gain.

## Two upper bounds

For arbitrary positive wⱼ=(1−ε sin²(πxⱼ/2))^(1/2), define the circulant Aᵢⱼ=(-1)^((j−i) mod 5) and λᵢ=∏ⱼ wⱼ^Aᵢⱼ. The equality λᵢλᵢ₊₁=wᵢ² follows by adding adjacent rows of A. Thus the amplitude gain is at most D=∑λᵢ: sum 2wᵢbᵢaᵢ₊₁≤λᵢbᵢ²+λᵢ₊₁aᵢ₊₁². If the bond at x₀ is weak enough that w₀²≤2/3, use a different dual. Set the λ at the two ends of this bond to √(2/3), and alternate λ=√(2/3) and λ=√(3/2) along the remaining path. Its gain is P=√24. Since P≤W below the crossover, this box is certified. For ε>ε₅, monotonicity of every primal gain in ε gives the path value from the bound at ε₅.

## Uniform comparison and derivative bounds

Let \(w_h=w(\pi/10)\), \(v_i=w_i/w_h\), \(\nu_i=\prod_jv_j^{A_{ij}}=\lambda_i/w_h\), and \(F=(\sum_i\nu_i-5)/\epsilon\). This continues smoothly to \(\epsilon=0\). The following cancellation formula for the normalized factors avoids dividing by \(\epsilon\):
\[
 \frac{v_i-1}{\epsilon}=
 \frac{\sin^2(\pi/10)-\sin^2(\pi x_i/2)}{w_h(w_i+w_h)}.
\]
For either product \(P\) in the numerator or denominator of \(\nu_i=N_i/Q_i\), telescope \(P-1\) into a sum of terms \((v_j-1)\prod_{k<j}v_k\). Then \((\nu_i-1)/\epsilon=((N_i-1)/\epsilon-(Q_i-1)/\epsilon)/Q_i\). Summing produces \(F\) with continuous formulas throughout the parameter box.

If qⱼ=log vⱼ, define q′barⱼ=q′ⱼ/ε and q″barⱼ=q″ⱼ/ε with derivatives in x, and ηⱼ=∑ᵢAᵢⱼνᵢ. The phase gradient is ηⱼq′barⱼ. The Hessian quadratic form of F in a direction z is
ε∑ᵢ νᵢ(∑ⱼ Aᵢⱼ q′barⱼ zⱼ)² + ∑ⱼ ηⱼ q″barⱼ zⱼ².
A+PA=2I for one cyclic shift P, so ||A||²=sec²(2π/5)=6+2√5<11. Consequently the operator upper bound is 11 ε maxᵢ νᵢ maxⱼ(q′barⱼ)² + maxⱼ ηⱼq″barⱼ. Boxes around the uniform point with negative operator upper bound are certified by strict concavity and the gradient there being parallel to the closure normal.

For other boxes the code can certify F directly or expand in x around the box midpoint projected into the simplex. The linear term upper bound uses enclosed midpoint derivatives, then solves the linear maximization on the box cut by sum x=1 via allocating free mass in order of decreasing coefficient. Gradient interval widths contribute the sum of each radius times its error bound. The second-order remainder is bounded above by half the positive part of the Hessian upper bound times the squared Euclidean radius. All bounds are uniform over the ε interval of the box.

## Exhaustive coverage and arithmetic

Range clipping uses necessary box and simplex bounds, plus x_i≤x₀; it never drops a feasible point. Bisection uses two closed children and therefore covers endpoints. All fixed-point dyadics use outward interval arithmetic with scale 2^52. Square root endpoints are enclosed by integer square roots. On [0,π/2], sine/cosine are enclosed by 14 alternating Taylor terms plus at most one unit of last place, since the positive next term is at most (8/5)^28/28! <2^-52. Each sinusoidal argument lies in [0,π/2] apart from outward approximation of π/2. The remainder statement holds up to 8/5. Sine is increasing and cosine decreasing on the exact input range. The total Hessian norm bound 11 and both special ε values can be checked with integer bounds.

The proof consists of the upper bounds and a finite exact-arithmetic witness that exhausts all boxes. The code and its run validate interval inclusions, without optimizing over a floating sample or testing hardware.

## Equality and worked example

The arithmetic cover leaves are of five types. An infeasible box contains no permitted vector. Direct and Taylor boxes require a strictly negative bound on F. In a local box the strict Hessian test plus symmetry confines equality to the uniform angle vector. For that vector the uniform dual is constant, so equality requires b_i=a_(i+1). The odd cycle forces both squared amplitudes to 1/2 at every site. At ε=0 the same argument applies with unrestricted angles.

Path-box equality is impossible at ε<ε₅ because P<W. At ε=ε₅, if no bond amplitude were zero, termwise equality in the alternating dual would require w_i²=λ_i λ_(i+1) on every bond. Thus all angles away from bond 0 would vanish, which makes w₀²=1−ε₅<2/3 in contradiction to tightness at that bond. Hence at least one zero bond is present. Removing all zero bonds splits the cycle into paths. A path on s vertices has gain at most 2√(floor(s/2) ceil(s/2)) by Cauchy–Schwarz on its alternating parities. If the pentagon splits into multiple paths, one is smaller and odd, with deficit s−√(s²−1)>5−√24. Therefore a maximizing point has a single zero bond. Equality then requires all angle at that bond and the parity masses to saturate Cauchy–Schwarz, giving the squared a-profile (0,2/3,1/2,1/3,1) along the oriented path. For ε>ε₅ any optimizer must already optimize at ε₅ by monotonicity. The winding gain strictly drops, while the path persists.

For example, a reference with minority branch probability p=1/9 has ε=32/81 and is in the winding regime. For p=1/8, ε=7/16 and the path is optimal. Squaring the physical mean coherence gives (5+C)/25 in each case. These are model predictions for ideal flagged loss, with no hardware measurements.
