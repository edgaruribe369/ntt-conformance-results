# Cyclic transition records

The source is uniform over **indexed** binary words of length $n=km$ with no adjacent ones, including across the seam. Rotations count separately when they give different words. The observed bit at position $i$ is the difference modulo two of bits $i$ and $i+k$, with indices reduced modulo $n$. We use $k\ge 2$ and $m\ge 1$. There is no read noise. Probabilities describe source ambiguity under this model.

## Reproduction

Run from this directory with Python 3.10 or later. The program uses only the standard library and no random sampling.

```sh
python3 -B records.py --check -v
```

This runs six tests and recomputes every CSV in memory for a byte comparison. Use `python3 -B records.py --write-csv` to regenerate all five tables. Without options the program runs only the tests. The CSV files report decimals with up to twelve significant digits. Counts and threshold decisions use integers. Treat the displayed decimals as rounded values, especially probabilities near one.

| File | Rows | Meaning |
|---|---:|---|
| `exact.csv` | 60 | Every factorization with $2\le km\le24$ and $k\ge2$. Direct enumeration visits 1,118,091 word and lag combinations. |
| `histograms.csv` | 619 | Frequency of each positive fiber size by record and by word, plus the number of flippable singleton positions by word. A blank record count means the statistic is defined per source word. |
| `bounds.csv` | 376 | Finite lower and upper ambiguity bounds and Poisson benchmarks for powers of two from 8 through 1024 and $m=2,\ldots,48$. |
| `thresholds.csv` | 24 | Least integer $m$ meeting each of three ambiguity targets for each lag. Includes both bounds at the previous and selected values. |
| `singleton.csv` | 235 | Finite singleton union, refined ambiguity upper bound, singleton proxy and MAP bounds on the same grid through $k=128$. |

## Direct counts and checks

A fiber consists of all admissible words producing one record. The uniform prior makes the conditional distribution uniform on the fiber. Thus ambiguity is the fraction of words in fibers larger than one, and maximum a posteriori (MAP) success is the number of distinct records divided by the number of source words. For example, at $(k,m)=(8,3)$, 83,279 of 103,682 words are ambiguous and there are 44,338 records.

The program groups source words directly by recorded label. Separately, it tests for valid flips of a contiguous run of residues or the complete complement. It compares these two ambiguity decisions for every enumerated word. For $n\le14$ it also applies each candidate run mask explicitly and checks both admissibility and label invariance. The $m=1$ cases provide an edge check because the label is always zero.

Let $F_0=0,F_1=1$ and let $L_n$ be the Lucas number. The source count is $L_n$. A specific run of length $s<k$ gives $(2F_{k-s})^m$ admissible source words. The full complement contributes two words for even $n$ and none otherwise. The run sum counts overlaps. Dividing it by $L_n$ and clipping at one gives the upper bound.

Write $N$ for the number of individually flippable residue classes. Columns `S1` and `S2` give $E[N]$ and $E[\binom{N}{2}]$. A specified nonempty selection of singleton flips is individually available when all neighboring residues are zero. For the circular spacings $d$ between **distinct forced zeros**, the joint word count is $(\prod F_{d+1})^m$. The lower bound is the maximum of zero, $S_1-S_2$, and $S_1^2/(S_1+2S_2)$.

For each target, the program starts at $m=1$ and checks successive integers. It verifies by integer cross multiplication that the lower bound strictly exceeds the target for every earlier integer and the upper bound meets it at the reported integer. It would stop with an error if the two bounds failed to decide any of these comparisons. This establishes the first admissible value for the tabulated cases without assuming monotonicity.

## Exact singleton recurrence

The spacings in this calculation are between **selected centers**. For a nonempty set of selected positions, put its positive circular gaps in order and call a gap of one short. A center contributes $2^m$ choices if its two incident gaps are long because both neighboring residues are forced zero. A center incident to a short gap is itself forced zero. A long gap $d\ge2$ contributes $F_{d-1}^m$ choices between the facing forced zeros. For $d=2$ those zeros coincide.

Put $A=2^m$, $B(z)=\sum_{d\ge2}F_{d-1}^m z^d$, and use the short and long gap states in that order.

$$
T(z)=\begin{pmatrix}z&B(z)\\ z&A B(z)\end{pmatrix},
\qquad D(z)=\det(I-wT)=1-w(z+AB)+w^2(A-1)zB .
$$

For $r$ selected centers the trace of $T^r$ sums the ordered gap lists. Choosing a starting residue and undoing the marking of one selected center gives a factor $k/r$. Expanding the product of singleton indicators therefore gives

$$
L_{km}\big(E[(1+w)^N]-1\big)=-k[z^k]\log D(z).
$$

The code uses $w=-1/b$, for $b=1,2$, and replaces $z$ by $bz$ to clear denominators. Write $d_j=[z^j]D(bz)$ and $g_j=[z^j](-z\,\frac{d}{dz}\log D(bz))$. Then

$$
g_j=-j d_j-\sum_{i=1}^{j-1}d_i g_{j-i},
\qquad E[(1-1/b)^N]=1+\frac{g_k}{b^k L_{km}}.
$$

Taking $b=1$ gives $P(N=0)$. Taking $b=2$ gives the proxy $Q=E[2^{-N}]$. The tests compare these values with direct enumeration and with separate inclusion-exclusion over every nonempty selection for $2\le k\le12$ and $m\in\{2,7,19\}$.

## Interpretation of the approximations

Let $U$ sum the probabilities for all proper runs of length at least two and the full complement. Let $V$ sum joint probabilities for adjacent singleton pairs. Outside the events in $U$, each valid competitor flips a subset of the individually available singletons, giving at most $2^N$ words in the fiber. Outside the events in $V$, every such subset is legal, giving at least $2^N$. This yields

$$
P(N>0)\le P(\text{ambiguity})\le P(N>0)+U,
\qquad Q-U\le P(\text{MAP success})\le Q+V .
$$

The program clips these intervals to the probability range. A sharper upper bound follows from entropy within each record. Represent a source given its record by the first $k$ bits $X$, which determine the rest. Given all other initial bits, bit $i$ has one or two admissible values, equally likely. Thus its conditional entropy in bits equals the conditional probability that it can be flipped. For a fixed record with fiber size $f$, the chain rule gives $E[N\mid y]=\sum_i H(X_i\mid X_{-i},y)\le\log_2 f$. Convexity then gives $E[2^{-N}\mid y]\ge 1/f$. Consequently $Q$ itself bounds MAP success from above. Column `map_upper` uses this sharper bound, while `map_upper_adjacent` retains the direct event estimate.

Columns beginning with `poisson_` compare the finite model with the limiting expressions $\lambda=k(2/(\varphi\sqrt5))^m$, $1-e^{-\lambda}$, and $e^{-\lambda/2}$, where $\varphi=(1+\sqrt5)/2$. These benchmarks play no role in the certified threshold decisions.

## Reference choices and source sensitivity

[Working paper](main.pdf) · [Source](main.tex) · [Source comparison](../PRIOR-WORK-3.md)

Run these additional checks from the same directory. The first two address recovery on an individual record. The last two evaluate the effect of a different source law or budget.

```sh
python3 -B reference.py --check -v
python3 -B multiplicity.py
python3 -B skew.py --check
python3 -B labels.py --check
```

- `reference.py` ranks legal prefixes, checks the reference on reconstruction and verifies eight worst-case bit budgets in `reference.csv`. The minimum fixed width is the ceiling of the base-two logarithm of the Lucas number at the lag.
- `multiplicity.py` checks every binary observation through length 12. Use `multiplicity(y, k, cap=2)` to classify an impossible, unique or ambiguous observation as 0, 1 or 2. Fallback requires access to the original source. A unique answer need not be right if the observation is damaged.
- `skew.py` recomputes the 52 rows of `skew.csv` with integer weights. Activity is the relative weight placed on a transition. The conditional transition frequency differs from the unconditioned one.
- `labels.py` uses `histograms.csv` and `exact.csv` to compute 409 label budgets in `labels.csv`. Labels here can depend on the complete source and observed difference record.

For example, a length-eight observation with two possible sources can be resolved by using the ranked reference.

```python
from multiplicity import multiplicity
from reference import encode, decode

x = "10000100"
y, rank = encode(x, 4, 2)
assert y == "11001100" and multiplicity(y, 4) == 2
assert decode(y, rank, 4, 2) == x
```
