# Integer certificate for the two adjacent reversals

Edgar Uribe

Run `python3 certify.py` using Python 3.9 or newer. The verifier uses
only standard-library integer arithmetic. It reads no files and uses
no assertions that could be disabled by an interpreter flag. Every
label count and sign count is included. For fixed c the hints are rounded
optimizing sizes from `contrast.csv`. A wrong hint can cause the verifier
to stop, but cannot justify an incorrect sign.

The two experiments have biases
$r_1=\sqrt{t/(125n)}$, $r_2=\sqrt{u/(125n)}$ and label probabilities
$w/(1+w)$ and $1/(1+w)$. In experiment A use $(t,u,w)=(1,9,1)$,
and in B use $(3,13,4)$. Thus $c=1/5$ is fixed while the physical
biases change with the block count. The certificate applies to the
common-size mathematical model, with outward bounds

| n | Lower bound for A minus B | Upper bound for A minus B |
|---:|---:|---:|
|319|0.000007049282193|0.000007049282195|
|320|−0.000014043797786|−0.000014043797785|
|321|0.000007059746837|0.000007059746847|

## 1. A lower likelihood with an exact error budget

For one sign bias $r=\sqrt{t/(125n)}$, let $H=2^{64}$ and compute
$b=\lfloor\sqrt{\lfloor tH^2/(125n)\rfloor}\rfloor$ by integer square
root. Then $(H-b-1)/H\le 1-r$ and $(H+b)/H\le 1+r$.
The verifier starts the zero-length row at integer $H$. To form the
next row, its entry at zero plus signs is the old zero entry multiplied
by $H-b-1$ and divided by $H$, rounding down. Entry $i>0$ is the old
entry $i-1$ multiplied by $H+b$ and divided by $H$, rounding down.
Induction gives nonnegative integers $X_{m,i}$ satisfying

$$
X_{m,i}/H\le (1+r)^i(1-r)^{m-i}.
$$

The same construction gives $Y$ for the other bias. At $k$ first
labels a sign word with $i,j$ plus signs of each type has integer score
$S=X_{k,i}Y_{n-k,j}$, with multiplicity
$\binom{k}{i}\binom{n-k}{j}$. Its surrogate likelihood $S/H^2$ is no
larger than its true likelihood $L$ against fair signs. This argument
does not require the two likelihoods to induce the same ordering.

Write $N=2^n$, $M_k=\binom nk w^k$ and $P=(1+w)^n$.
The sum of true likelihoods over a row is exactly $N$ by the binomial
theorem. The unconditional expected deficit is therefore exactly

$$
E=\frac{1}{NH^2P}
\sum_k M_k\left[
NH^2 -
\left(\sum_i\binom ki X_{k,i}\right)
\left(\sum_j\binom{n-k}j Y_{n-k,j}\right)
\right].
$$

For every row-wise randomized selection of common fair size $q$, the
advantage with the true likelihood exceeds or equals the surrogate
advantage and differs by at most $E$ after averaging. Indeed every
selection probability belongs to $[0,1]$. Taking maxima over selections
and $q$ preserves these two bounds.

## 2. Certifying the optimum of the surrogate

For a given integer rank $R$ sort each row's $N$ scores in descending
order, counting repetitions. Let $T_k(R)$ be the sum of its top $R$
scores and $h_k(R)$ its score at position $R$, using one-based ranks.
The verifier searches for the latter integer using monotone rows.
For each first factor $x$, the second factors $y$ such that
$xy>h$ are those above $\lfloor h/x\rfloor$. Suffix tables give
their count and score sum including binomial multiplicities. The
verifier checks the second factors are sorted and independently checks
the final answer by counting scores strictly above and equal to $h$.
It requires $\#(S>h)<R\le\#(S\ge h)$. Thus adding enough copies of
$h$ to the strict tail gives $T_k(R)$ exactly. The same supporting
score may be reused for a larger rank within the verified tie.

Linearly interpolate the top sums in the real rank. The numerator
$V(R)=\sum_k M_k(T_k(R)-RH^2)$ of the surrogate advantage is concave,
with common denominator $NH^2P$. A supporting slope is
$G(R)=\sum_k M_k(h_k(R)-H^2)$ because each rank adds a nonincreasing
score. The verifier takes two integer ranks $l,r$ close to the
suggested fraction times $N$ and checks $0<l<r<N$,
$G(l)\ge0$ and $G(r)\le0$. The left support bounds every rank up to
$r$ by $V(l)+(r-l)G(l)$. For ranks beyond $r$, the right support
bounds them by $V(r)$, which satisfies the same upper bound.
Evaluating at $l$ gives the lower bound. Hence the true distance obeys

$$
\frac{V(l)}{NH^2P}\le D_n\le
\frac{V(l)+(r-l)G(l)}{NH^2P}+E.
$$

Finally subtract the opposite endpoints of the two experiments using
integer cross products and check the asserted strict sign before
converting the endpoints to decimals. The displayed lower endpoint
uses floor and the upper endpoint uses ceiling, including for
negative values.

## 3. Fixed physical settings

The second pass uses the same block lengths but the bias denominator
is always 125 × 320. Only factor generation uses the calibration length.
The central case is identical. The additional size hints for profile B
come from a separate call to the floating-point evaluator with
c = sqrt(n/320)/5, and are not in the constant-c CSV. All hints are
untrusted. The same slope and tie checks apply. The two additional
intervals and the common central case are recorded in certificate.txt.
