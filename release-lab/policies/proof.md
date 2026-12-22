# A minimum set of counts for a list of binary decisions

Edgar Uribe

## Scope

Use a fixed roster with two scores per record. Index their pooled distinct levels in increasing order from 1 to $m$. Set $A_j,B_j$ to the two cumulative marginal counts, $C_j$ to the number of records with both scores at or below level $j$, and $D_j=A_j+B_j$. All counts are zero at the empty prefix and $C_m=N$. The marginal bounds are $L_j=\max(0,D_j-N)$ and $U_j=\min(A_j,B_j)$.

A question is whether $C_j\ge b$ for a given index and integer bound. For example, if a score passes at or above a cutoff, take $j$ as the number of occupied levels strictly below the cutoff. New failures number $B_j-C_j$. A cap $k$ is met exactly when $C_j\ge B_j-k$.

For a given observed diagonal, disclose exact counts at some internal coordinates. Every admissible pairing with these same disclosures and marginals must yield the same answer to **every** question. The decoder treats coordinates as equalities only. It receives no hints through which selection algorithm produced them.

## Individual certification intervals

Remove questions with $b\le L_j$ or $b>U_j$ since the margins settle them. For each remaining question put $E_i=D_i-C_i$, the number with at least one score at or below level $i$. Both $C_i$ and $E_i$ are nondecreasing. Define

$$
x=\min\{i:C_i\ge b\},\qquad y=\min\{i:E_i>D_j-b\}.
$$

Both searches succeed. Indeed $0<b\le U_j\le N$ and $0\le D_j-b<N$ for remaining questions. Define the closed interval of internal certifying indices by

- $[x,y-1]$ if the answer is true,
- $[y,x-1]$ if the answer is false.

Each interval contains $j$. To verify this and necessity, take the nearest retained levels $a\le j\le r$, counting the two free endpoints. If $j$ is retained, use $a=r=j$. By the [integer feasibility and envelope proof](../checkpoints/proof.md), the attainable extreme values are

$$
\ell_j=\max(L_j,C_a,D_j-E_r),\qquad
u_j=\min(U_j,C_r,D_j-E_a).
$$

For a true answer we need $\ell_j\ge b$. This holds exactly when $C_a\ge b$ or $E_r\le D_j-b$. These conditions cover the left and right halves of the first interval. For a false answer we need $u_j<b$. This holds exactly when $E_a>D_j-b$ or $C_r<b$, giving the second interval. The strict inequality on the false side matters for tied scores.

Consequently each answer requires one retained coordinate anywhere in its interval. Multiple retained values outside the interval cannot jointly certify it. An attainable extreme would still reverse the answer. One coordinate can serve several questions.

## Minimum cardinality

Sort the intervals by increasing right endpoint. Whenever the last chosen index is outside the next interval, choose that interval's right endpoint. Every interval now contains a chosen index. The intervals that triggered selections are pairwise disjoint because each starts strictly to the right of the last selected endpoint. Any solution needs at least one index per such interval. This proves optimality by the standard greedy interval stabbing argument. More than one optimal schedule can exist.

With $q$ questions, building $E$ and the intervals costs $O(m+q\log m)$ using binary search. Sorting and scanning cost $O(q\log q)$ with $O(m+q)$ space. Different adapters are separate grids, so their optima add when each disclosure belongs to one grid and every answer is required separately. Allowing cross-grid summaries, arbitrary encoded messages, or just one overall decision changes the optimization problem.
