# Recovering a paired threshold profile from selected counts

Edgar Uribe

## Model

Sort the union of occupied levels and index it by $1,\ldots,m$. Remove any level empty in both arms, since all cumulative counts repeat there. The $N$ records share a common roster. Let $A_j,B_j$ be the marginal numbers of scores at or below level $j$, and let $C_j$ count records with both scores at or below that level. Write $D_j=A_j+B_j$ and $d_j=D_j-D_{j-1}>0$. All prefixes at index 0 are empty.

A score passes when it equals or exceeds the cutoff. Choose $j$ as the last score level strictly below the cutoff, or 0 if none exists. The counts of new failures, recoveries and joint passes are $B_j-C_j$, $A_j-C_j$ and $N-D_j+C_j$. The number with their minimum at or below the level is $D_j-C_j$. Thus the diagonal and both margins determine the whole common-cutoff table. This is the diagonal of the raw-score empirical joint distribution. With different margins it generally differs from a diagonal in percentile coordinates.

## 1. Integer feasibility

A vector of integers $C$ is attainable exactly when $C_0=0$, $C_m=N$ and, at every occupied level,

$$
L_j=\max(0,D_j-N)\le C_j\le U_j=\min(A_j,B_j),\qquad
0\le C_j-C_{j-1}\le d_j .
$$

**Necessity.** Overlap satisfies the two-set bounds. Each pair entering the overlap uses at least one newly arrived observation.

**Construction.** Process levels in increasing order. At level $j$, let $p=A_{j-1}-C_{j-1}$ and $q=B_{j-1}-C_{j-1}$ be the two old unmatched counts. The new left and right masses are $x,y$. To form $k=C_j-C_{j-1}$ new pairs, the constraints give

$$
0\le k\le\min(p+x,q+y,x+y).
$$

Match $r=\min(p,y,k)$ old left observations to new right observations. Match $s=\min(q,x,k-r)$ old right observations to new left observations. The remaining $h=k-r-s$ pairs can use new observations on both sides. Indeed, $k-r\le x$ follows from $k\le p+x$ and $k\le x+y$, so $h\le x-s$. If $h>0$, then $s=\min(q,x)$ and likewise $k-s\le y$, giving $h\le y-r$. Unmatched observations carry forward. Every pair created at this step has maximum level $j$. Old observations are never paired together. The terminal value $N$ exhausts both sides. This constructs an actual integer table.

## 2. Exact intervals

For feasible disclosed endpoints $C_a,C_b$, define on $a\le j\le b$

$$
\ell_j=\max(L_j,C_a,C_b-D_b+D_j),\qquad
u_j=\min(U_j,C_b,C_a+D_j-D_a).
$$

Every feasible sequence lies between these limits by summing the step constraints in both directions. The two envelopes are themselves feasible sequences on this segment. Each term is nondecreasing and its step at $j$ is at most $d_j$. Finite maxima and minima preserve both properties. The observed feasible sequence lies between the envelopes, so neither crosses the opposite marginal bound. Both meet the disclosed endpoints. Either envelope can replace this segment in the observed sequence, preserving all exterior constraints. By the construction above, both alternatives are realizable.

Thus a segment is uniquely determined exactly when the bounds coincide at every interior level. A directed edge $a\to b$ for each such segment yields a shortest-path algorithm. Each path with $k$ edges uses $k-1$ internal checkpoints, and every determining set gives such a path. Testing all segments directly takes $O(m^3)$ time and the solver stores $O(m)$ working values.

## 3. A unique least schedule

Select every internal index $j$ where $\ell_j<u_j$ for the single interior point between $a=j-1$ and $b=j+1$, evaluating both endpoints at their observed values.

**Every selected index is necessary.** An alternative integer value can replace $C_j$ with all other coordinates unchanged. Any determining set omitting that index admits both paths.

**The selected indices suffice.** Suppose another feasible vector $C'$ agrees on all selected indices but differs elsewhere. First suppose the set $P=\{j:C'_j>C_j\}$ is nonempty. Each of its indices has room under its marginal upper bound. Raising $C_j$ alone by one can be blocked only by a saturated incoming step or a zero outgoing step.

- If $C_j-C_{j-1}=d_j$, draw an arrow from $j$ to $j-1$. Feasibility of $C'$ forces $j-1$ into $P$.
- If $C_{j+1}=C_j$, draw an arrow from $j$ to $j+1$. Feasibility forces $j+1$ into $P$.

Neither endpoint can belong to $P$. A cycle on a line would need two opposing arrows across one step, requiring that step to be both zero and saturated, impossible because $d_j>0$. A finite acyclic graph has a sink. Its count can rise alone by one, so the selection rule would have retained it, a contradiction.

If any coordinates decrease, apply the same argument to the decreasing set. A zero incoming step requires the left neighbor to decrease, and a saturated outgoing step requires the right neighbor to decrease. Again a sink yields a single-coordinate change. Hence no alternative exists.

Selection and reconstruction each take $O(m)$ time after the grid is sorted. Every determining set contains all selected indices, so they form the unique least one. This proof applies to exact count disclosures with all integer pairings allowed within the grid. Extra matching restrictions, side information from an encoding scheme, noisy counts and unequal cutoffs require separate analysis.

## Background

The overlap bounds are classical. See [Nelsen et al., 2004](https://doi.org/10.1016/j.jmva.2003.09.002) on bivariate distributions with given margins and partial joint data. The minimum and maximum identities are standard in reliability theory, as in [Deshpande et al., 2007, section 2.2, equations 4–5](https://www.isid.ac.in/~statmath/2007/isid200706.pdf#page=8). No priority claim is made.
