# Exact sequential majority experiments

These calculations use Python 3.11 or later and the standard library. They require no network access or simulation. Run with assertions enabled in this directory.

```sh
python3 -B audit.py
python3 -B study.py --check
python3 -B caps.py --check -v
python3 -B wine.py --check
```

The audit runs seven tests. The second command rebuilds the five tables in memory and compares every byte. To replace the five CSVs, omit `--check`. Use `python3 -B wine.py --check` to check the separate Wine example from the included vote histogram.

## Problem and computation

The fixed input has odd length n. Its number of ones is either at least K = (n+d)/2 or at most L = (n−d)/2, where d is positive and odd. Inspect a uniformly shuffled list of distinct positions. After t reads and r ones the signed lead is s = 2r−t. On stopping choose its sign, using a fair coin at zero. Randomization before the first read is permitted.

`majority.py` assigns equal prior mass to the two boundary populations K and L. For an ordered prefix with r ones, A = C(n−t,K−r) and B = C(n−t,L−r) count its completions. A stop has error count min(A,B) and zero additional reads. A continuation adds the two children's error counts and charges A+B reads plus the children's read counts. Compare error plus cost times reads using integer cross products. Reflection halves the state space. Only states where both compositions remain possible need a decision. Every other state stops. The program verifies that each continuation region is an initial segment in absolute lead on the allowed parity class.

At the root divide both counts by 2 C(n,K). To achieve a target error, start with the zero-read and zero-error policies. For two candidate points ordered by increasing mean, choose cost equal to their error drop divided by their read increase. Solve the Bellman problem at that price and refine the bracket until the minimizing policies span the desired error. Choose the later policy once at the start with probability (early error − target)/(early error − late error). The chosen mixture has exactly the target risk and achieves the supporting-line lower bound on expected reads. The zero-error design stops as soon as either symbol occurs L+1 times. Its mean at the boundary is (L+1)(n+1)/(K+1).

The deterministic fixed alternative uses the first length with boundary error at most the target. The randomized fixed alternative draws its length independently of the observations, using the lower convex hull of all fixed-length risks. Intermediate lengths can be skipped. A separate forward count uses every possible stopping prefix and counts its suffixes at the specified true composition. This recovers the error and the entire law of the stopping time independently of the backward recursion.

## Tables

- `designs.csv` covers 64 settings. The sizes are 31, 63, 127 and 255. Margins are 1 and the odd values near one tenth, one quarter and one half of the size. The error ceilings are 0.1, 0.05, 0.01 and 0.001. Each row compares adaptive, deterministic fixed, randomized fixed and zero-error designs. The gain percentage uses the randomized fixed mean as its denominator. Read-count quantiles refer to the adaptive mixture on a boundary population.
- `certificates.csv` supplies exact fractions for every tradeoff calculation. The dual value equals error plus cost times mean for each tied endpoint and for the mixture. The probability assigned to the longer fixed count is independent of the adaptive mixture weight.
- `policy.csv` describes the n = 127, d = 31, target = 0.01 example at every time from 0 through 127. Choose the late column with the exact probability in `certificates.csv`, approximately 0.68791639422931. At each t continue if and only if the absolute lead is at most the indicated cutoff. A cutoff of −1 always stops. Only t = 21 differs between columns. The last two columns give the unconditional probability of stopping exactly at t and the chance of needing more than t reads on the boundary population.
- `margins.csv` applies that same rule to all 64 positive true margins. Reflection gives the negative-margin results. Rows with `promised=0` illustrate violations of the margin assumption. Their error can be much higher than 1%. Adjacent rows are checked for monotonicity of both error and the entire stopping-time tail.
- `frontier.csv` reports every supporting segment for (31,7) and (127,31), with 68 and 1,131 segments respectively. The endpoints are the earliest and latest Bellman optimizers at the exact cost. Divide the final four integer totals by `scale` to recover the exact mean and error at each endpoint.

Decimal columns show up to 14 significant digits. Very short frontier segments can disappear with this rounding. All decisions, equality checks, quantiles and mixtures use integer or rational arithmetic. Import the large integers and fractions as text if using a spreadsheet.

## What the tests check

`audit.py` enumerates all ordered binary words through nine bits. It separately optimizes a full, unfolded prefix tree at supporting prices and compares its exact value with each endpoint and mixture. Other checks compare the fixed envelope against every pair of lengths, evaluate the outward transition of the absolute lead at attainable states, verify the zero-error mean, inspect the continuation cutoffs, and reconstruct the smaller tradeoff frontiers. These finite checks complement the proofs in the paper.

## Deadlines and measured inputs

[CAPS.md](CAPS.md) explains the finite deadline variant, five additional tests and [87 cap comparisons](caps.csv). [WINE.md](WINE.md) gives the UCI source, attribution, pinned input hash, fold assignment and optional refit procedure. The ordinary offline check uses [the saved vote counts](votes.csv) to reproduce [24 evaluation rows](wine.csv). It integrates over inspection orders exactly. The predictor is an experimental construction and its running time was not measured.

[Working paper](main.pdf) · [LaTeX](main.tex) · [Literature comparison](../PRIOR-WORK-4.md) · [Collection verification](../verify-fourth.py)
