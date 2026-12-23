# Hard limits on sequential majority reads

The population contains $n$ fixed binary values. Its absolute majority margin is at least $d$, with $n$ and $d$ positive and odd. A hard cap $R$ limits the number of values the decision can inspect on **every** path. A 99th percentile constrains only a fraction of paths.

## Reproduction

Use Python 3.11 or later in this directory with `majority.py` and `study.py` present. The calculations use the standard library. Run with assertions enabled.

```sh
python3 -B caps.py --check -v
```

The command runs five tests and verifies every byte of `caps.csv`. Use `python3 -B caps.py --write-csv` to regenerate the table. Without either option the program runs just the tests.

## Results

The table has 87 rows covering three margins and 29 caps at $n=127$ and target error $1/100$. Of these settings 52 are feasible. The following are the smallest feasible caps, each verified against the immediately preceding cap.

| Margin | First feasible cap | Error floor at that cap | Expected reads at 1% | 95th percentile | 99th percentile | Actual maximum |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 101 | 0.00995050 | 87.2465 | 99 | 101 | 101 |
| 31 | 53 | 0.00822851 | 30.7102 | 50 | 52 | 53 |
| 63 | 17 | 0.00796679 | 8.7397 | 15 | 17 | 17 |

The error floor is the smallest achievable error under the cap. A design can use the allowed error above that floor to stop sooner. At margin 31, a cap of 52 has a floor of 0.01017924. At 53 reads the target becomes feasible. Increasing the cap to 54 leaves the same optimal mean and the actual maximum stays 53. With no extra limit, the corresponding mean is 26.9051 and the maximum is 97.

The program computes the entire stopping distribution by forward counting at **both** boundary margins $+d$ and $-d$ and verifies that they agree. Each quantile is the first integer where the cumulative probability reaches its specified level. The maximum is the last read count with positive mass. All means, mixtures, decisions and quantile comparisons use rational arithmetic. Decimal columns use up to 14 significant digits. Columns ending in `_exact` are integer or fractional strings. Blank policy fields identify infeasible settings.

## Calculation

At the boundary compositions $K=(n+d)/2$ and $L=(n-d)/2$, a prefix with $r$ ones in $t$ reads has completion counts $A=\binom{n-t}{K-r}$ and $B=\binom{n-t}{L-r}$. At $t=R$ forced stopping contributes the pair $(\min(A,B),0)$ for each prefix. The second entry counts future reads. Earlier levels use the same exact price comparison as the unrestricted recursion. If $R\ge n-d+1$, the unrestricted problem already decides by the cap.

The optimal fixed-$R$ classification error is also the error floor for a cap of $R$. A rule with the full prefix could reproduce any earlier stopping decision by ignoring the surplus bits. The best classification of that full prefix depends on the sign of the observed lead, breaking ties fairly. Monotonicity in $R$ follows by the same argument. Targets below the floor raise `ValueError`. At the floor the zero-price recursion stops on equal costs to minimize reads among minimum-error policies. A target of one half allows an immediate fair guess, even if $R=0$. Intermediate targets use the supporting-price mixture from `Problem.design`.

## Reading values on demand

```python
from fractions import Fraction
from random import Random
from caps import CappedProblem, decide

votes = [1] * 79 + [0] * 48
design = CappedProblem(127, 31, 53).design(Fraction(1, 100))
label, count = decide(len(votes), votes.__getitem__, design, Random(17))
print(label, count)
```

Replace `votes.__getitem__` with a callback `read(i)` that fetches one fixed bit by zero-based index. The callback must return a Python integer 0 or 1, or a Boolean. The function returns the majority label and number of actual callback calls. A partially shuffled index map uses space proportional to the number read. Each requested index is distinct. The routine never fetches a value after the policy stops. A random draw chooses the policy once using the exact numerator and denominator, and an independent fair draw breaks a tie. Supply an independent generator implementing uniform `randrange(stop)`. The example seed makes one demonstration repeatable. Reusing that seed for each decision would repeatedly select the same random path.

The one-run example is separate from all table calculations. Small exhaustive tests optimize a full prefix tree without reflection, verify minimum reads at the floor, check both natural and forced horizons, and explore random index choices and ties to compare the callback's exact law against the forward count. The stated error guarantee requires the promised margin, fixed input and independent random sampling. The callback itself cannot verify the unobserved margin.
