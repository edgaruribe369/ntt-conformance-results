# Checkpoint audit and reproducibility record

Review date 23 December 2026. An AI reviewer examined the derivations separately from the authoring process and implemented the checks in this folder. These are analytic and computational consistency checks. External peer review, a machine-checked proof and field validation remain open.

## Independent rerun

Use Python 3.11 or newer in normal mode from this directory. The first command uses the published CSV tables alongside this folder. It imports no code from the earlier implementations. The last two commands run with the single script alone.

~~~sh
python3 -B independent.py
python3 -B independent.py --capacity 1260 12 133 2 29
python3 -B independent.py --deadline 12060 12 133 2 29
~~~

Both query modes take a time allowance, write duration, protected restore duration, interruption count and attempt cap. The first time allowance is extra slack, the second total time. The outputs are 10,830 and 10,801 useful slots respectively. These numbers describe two contracts under the same model.

| Audit | Independent calculation | Result |
|---|---|---|
| Discrete reserve | Maximize work on a slack-indexed grid and test the reported minima at their stated slack and one slot below. | All 1,392 entries across three cap choices in 464 enclosure rows matched. Some entries recur across rows. |
| Interval arithmetic | Evaluate additive constants as rational numbers and round each endpoint outward to millionths. | All 464 pairs matched. The analytic comparison theorem still requires its proof. |
| Admission | Compare work capacity to the target at 1,260 and 1,380 extra seconds using each row's integer costs. | All 7,272 decisions in 3,636 model rows matched. The source scenarios share parameters. |
| Deadline probability | Count winning words of slot outcomes by optimizing backwards over volatile progress. | Exact equality on 549 adaptive numerators, 315 guarded numerators and their denominators. All 783 remaining protected states were infeasible. |
| Two-interruption exponent | Integrate the normalized capacity equation after removing the endpoint singularity. | A logarithmic secant gave 3.61803398874989. The normalized gap at the final point was 0.09004148942583. |

The stochastic calculation assigns 96 equiprobable symbols to each wall slot. One symbol interrupts exposed work. Protected and unused slots accept all 96 symbols. At an interior compute boundary the two options are to compute one more unit or to start a charged two-slot write. The sweep retains the better feasible option. In a guarded state an impossible continuation discards the action even if that continuation has arbitrarily small probability. The comparison checks the stored optimum values at the original parameters. It does not recompute fixed-list rankings or tie choices.

## Analytic checks and boundaries

1. The last-slot failure on a save consumes a credit and leaves the original work. Earlier failures use weakly less time and no more credits. The subtraction of $hr$ from the reserve applies at positive work because every successful nonterminal save leaves positive work. The boundary at zero work must be set separately.
2. In the joint exchange argument the pair product is invariant under opposite powers of the transform variable. The sign follows only after cumulatively summing in time, requests and interruptions. The conditional-hazard proof requires an upper bound after every observed history, including the controller's action. A marginal rate cannot substitute for that ceiling.
3. At the singular start of the continuous construction the explicit large-offset solution joins at $K=t^2/2$. The preceding inverse is monotone in work, so the squared difference between two solutions with the same offset cannot increase. Off the origin the positive-work inverse is locally Lipschitz. In the discrete comparison, the lower bound uses budget $b+1$ and the upper uses $b-h>0$. On the upper side rounding the segment upward leaves no more work after success. The error term is charged on a decrease of the interruption level.
4. On the last interval put $u=t+1$ for offset one and $a=K/u^2$. Direct differentiation gives $da/d\log u=1-Q\sqrt a-2a$ with $Q=\beta_{h-1}$. At $a_*=\beta_h^{-2}$ the negative derivative has magnitude $2+Q\beta_h/2=1+\beta_h^2/2$. The proof in the paper connects this rate to the excess over the plateau. For two interruptions the quadrature starts at $u=5/2$, $a=9/50$, sets $a_*-a=(a_*-9/50)e^{-x}$ and integrates
   $$\frac{d\log u}{dx}=\left(2+\frac{Q}{\sqrt{a_*}+\sqrt a}\right)^{-1}.$$
   This avoids solving the implicit equation from the paper. The code compares 4,096 and 8,192 Simpson panels per interval on $[0,48]$ and $[48,96]$ with 80-digit decimal arithmetic. The two final distances from saturation yield the secant. The smaller distance is about $2.7472\,10^{-12}$ and its gap is about $1.3364\,10^{-43}$. Agreement of the two resolutions is a sensitivity check. No rigorous quadrature error bound is claimed.
5. For layout-specific costs with one interruption, a save in position $p$ occurs in the costs of $m+2-p$ segment constraints. Each new layout contributes its restart time once. Adjacent lower-envelope increments bound the prefix costs by telescoping. Selecting the smallest maximizing count makes the final marginal gain strictly positive when a save is used. The stated restart-spread condition then makes every useful segment positive, even at equality in that condition. The mixed difference of the cost array is the product of a weight difference and a write-cost difference, nonpositive under decreasing weights and increasing write times. The single-restore subtraction above is specific to a common recovery duration.

## Additional literature check on the inverse computation

A first search paired bounded faults with worst-case slack, checkpoint intervals and maximum task length. [Bettati, Bowen and Chung (1992)](https://people.engr.tamu.edu/bettati/Papers/rtss92.pdf) already optimize intervals for a prescribed failure allowance. Their paper identifies the IEEE Workshop on Imprecise and Approximate Computation, pages 45–49, as the venue. [Zhang, Chakrabarty and Swaminathan (2003)](https://cecs.uci.edu/~papers/compendium94-03/papers/2003/iccad03/pdffiles/03c_4.pdf) give a bounded-fault analysis for equidistant checkpoints.

A second search paired fixed-length reservations with maximum work, adaptive placement and dynamic programming. [Bougeret et al. (2011)](https://www.lirmm.fr/~bougeret/publis/sc2011.pdf) maximize expected work before the next failure in one of their formulations. [Benoit et al. (2024)](https://conferences.computer.org/sc-wpub/pdfs/SC-W2024-6oZmigAQfgJ1GhPL0yE3pS/555400a508/555400a508.pdf) study expected completed work in fixed-duration executions, including adaptation after failures. Their work is a close comparator for the absolute reservation query.

The distinguishing combination examined here is a guaranteed useful target, an attempt cap consumed by failed writes, replanning after rollback and an integer sweep indexed by extra time. Maximizing work, inverting a monotone value function and tracking a moving crossing are familiar ideas. These searches cannot establish historical priority for the combination.

