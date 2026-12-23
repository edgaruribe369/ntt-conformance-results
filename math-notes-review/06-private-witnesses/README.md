# Private witnesses in a paired hyperplane cover

These offline calculations concern an OR of m local indicators and one aggregate indicator on 2m input bits. Each local indicator tests whether its pair differs. The aggregate tests whether the sum of first bits equals the sum of second bits. A fault forces one indicator to zero. A vector exposes that fault if and only if its indicator was the only one active. Coverage means exposing every candidate single fault at least once, across hypothetical separate runs on the same test set.

## Reproduce

Use Python 3.11 or newer with the standard library. Run the following in this directory.

```sh
python3 -B audit.py
python3 -B study.py --check
```

The first command runs eight independent checks. The second recomputes all 233 rows and compares the CSV bytes. Neither command writes files. Running `python3 -B study.py` without the flag replaces the three CSVs. No external inputs, random seeds, dependencies or network calls are needed.

## Model

Pair mismatches are independent within each vector and across attempts. With mismatch probability q shared by all pairs, the aggregate-only coupon has probability G = (1−q)^m. Each of the m local-only coupons has probability a = q(1−q)^(m−1). Two or more mismatches give an idle outcome. If both bits are generated independently with common probability p of one, then q = 2p(1−p). The smaller solution is reported.

The exact fixed-attempt coverage probability follows by inclusion–exclusion. For each subset of coupons, its missing probability after n attempts is (1−sum of its masses)^n. The alternating sum groups equal masses. The Poisson version uses a random number of attempts with mean t, so the corresponding probability of full coverage is the product of 1−exp(−t times mass) across coupons. The columns distinguish those two experiments.

## Tables

- **deadlines.csv** has 114 rows. Each scenario is evaluated at 95%, 99% and 99.9% full coverage. The fair case has q = 1/2. The half, nominal, high and double cases have q = c/m for c = 0.5, 1, 1.5 and 2 when feasible for iid bits. The eighth_bit case sets p = 1/8 and q = 7/32, for m at least 8. Labels are retained when two settings coincide for small m. `fixed_n` is the least fixed count that meets the target. `union_n` is the least count for which the sum of individual miss probabilities is at most one minus the target. `poisson_mean` is the approximate solution in the Poisson experiment. `poisson_at_fixed_n` evaluates that experiment at the integer deadline. The two margin columns show the gaps below and above target for the preceding and current integer in the fixed experiment. The exact mean is calculated with a rational harmonic sum and beta product.
- **stress.csv** has 85 rows. The baseline is the 99% integer deadline at q = 1/m. Each variant reports its coverage at that original count and the revised count required for 99%. The round_bit setting is the number b of fractional bits. Round the ideal p to the nearest multiple of 2^(−b), including zero, with ties upward. Zero eliminates all local coupons and makes the deadline infinite. The eighth_bit case instead fixes p at 1/8. Drift is a relative percentage change to q. Thinning credits a local detection independently with probability theta given a private event, applying to one or all locals. The aggregate detection remains perfect and lost detections become idle. Values labeled `<1e-20` have a certified upper endpoint below that threshold.
- **limit.csv** has 34 rows at q = 1/m. For offset x with log(m)+x positive, take n = floor((log(m)+x)/a). Compare fixed and Poisson coverage against the Gumbel CDF exp(−exp(−z)) both at z = an−log(m) and at the requested x. The final column reports a times the expected count minus log(m).

The time conversion assumes an illustrative one million vectors per second. No timing measurements were taken. Direct selection in the perfect-detection model needs exactly m+1 vectors. Use the zero vector, then each of the m vectors with exactly the first bit in one pair set. A single vector can cover at most one candidate. The direct count presumes control of the full input word.

## Numerical guarantees

`collector.py` keeps coupon masses as exact fractions. Each power with base in [0,1] is evaluated by squaring on a binary grid of spacing 2^(−b), rounding down after input conversion and each multiplication. If the power is n, the downward error in grid units is at most 2n. A leaf costs at most one unit. Multiplication adds at most the two operand errors plus one unit, since both operands lie in [0,1]. Expanding the squaring computation into a tree gives n leaves and n−1 internal nodes. The zeroth power and endpoint bases are exact.

The working bit count starts at max(224, m + 2 bit_length(n) + 90). The positive and negative integer coefficients carry the individual power errors into separate rational bounds for the full sum. Every finite integer threshold in the tables is checked by a strict upper bound below the target at n−1 and a lower bound at least the target at n. This also applies to the union calculation. The starting guesses and Poisson estimates use 85-digit decimal arithmetic for the Poisson equation and 80 digits for the union guess. The reported noninteger values are rounded to 14 significant digits. The Poisson estimates are numerical approximations.

`audit.py` directly enumerates vertices through ten input bits and evaluates the linear equations. It separately propagates the distribution of the set of seen coupons by exact rational arithmetic, solves the first-step equations for the mean, checks integer boundaries and interval arithmetic, and tests asymmetric examples before and after equalizing two mismatches while keeping the aggregate mass fixed. These calculations illustrate the mathematical model and do not establish field reliability.


## Optimality versus a feasible design

[Working paper](main.pdf) · [Source](main.tex) · [Source comparison](../PRIOR-WORK-3.md)

Run `python3 -B optimality.py --check` for four additional tests and 75 certified integer optima in `optimality.csv`. Without the flag the command regenerates that file. The class consists of stationary independent pair mismatches, independent attempts, complete coverage of all individual indicator faults and perfect detection. The repeated-exposure test checks a separate extension of the balancing argument.

The universal lower bound drops the aggregate condition and maximizes the common local probability. The nominal upper bound uses q = 1/m. Column `gap` measures the difference between those two bounds. For 70 cases the bounds coincide. At two pairs the program uses rational interval subdivision for all five targets. In these cases `boxes` counts intervals checked, and `attaining_q` gives one rate meeting the minimum count. In particular, at two pairs and 95% coverage the nominal 15 draws in `deadlines.csv` can be reduced to 14. The last column measures the relaxation's margin below target one attempt before the universal lower bound.

The seven-level hardware comparison additionally requires independently generated bits with probabilities from 1/8 through 7/8 in steps of 1/8. It describes a modeled constraint. It excludes phased distributions, dependencies within pairs and direct pattern selection.
