# Independent validation of rank-based conformance evidence

Edgar Uribe, 24 December 2026.

This check uses explicit finite subspaces represented by sets of binary vectors. It uses neither Gaussian elimination nor the implementation being validated. Its hypotheses concern verified linear arithmetic residuals and a finite ideal lattice of migration events.

## Scalar rank deficit

Take a finite-dimensional residual space $V$ over a field, a prior row span $S_0\subseteq V^*$, and target row spaces $B_t\subseteq V^*$. Observations represented in $S_0$ assert zero residuals. For any subcollection $T$, take $W=\sum_{t\in T}B_t$. The target is implied by the existing observations exactly when $W\subseteq S_0$. Sufficiency is linearity. For necessity, extend a basis of $S_0$ by a row $w\in W\setminus S_0$, then choose a residual annihilating that basis of $S_0$ and evaluating to one on $w$.

The minimum number of additional freely selectable scalar equations is
$\dim((W+S_0)/S_0)$. Each scalar equation enlarges the existing span by at most one dimension. Representatives of a basis of the quotient attain the lower bound. Observations must agree on the same modeled residual, including the implementation and configuration to which it is bound. If physical probes come in groups or are restricted to a catalog, this is a rank bound on scalar equations. Catalog size, number of probe calls, and elapsed time are separate quantities. For example, over the two-element field a target row $(1,0)$ needs both catalog rows $(0,1),(1,1)$ despite deficit one.

## Exact singleton representation

Let $P$ be the finite poset of completion events and $I$ an ideal of completed events. Each pending obligation is a pair $(F_t,B_t)$ with an exit set $F_t\subseteq P$. The obligation is pending exactly when $I\cap F_t=\varnothing$. Work in $V^*/S_0$ and use $W(I)$ for the span of all pending rows. This is antitone on ideals.

Define $J_F=P\setminus\uparrow F$, the greatest ideal avoiding $F$, including $J_{\varnothing}=P$. Write $J_e=J_{\{e\}}$, $C=W(P)$, $D_e=W(J_e)$ and $G(I)=C+\sum_{e\notin I}D_e$. For $e\notin I$, $I\subseteq J_e$, so $G(I)\subseteq W(I)$.

**Claim.** The following are equivalent.

1. $W$ has an exact representation by a constant space and singleton-pending row spaces.
2. $G(I)=W(I)$ at every ideal.
3. $B_t\subseteq C+\sum_{f\in F_t}D_f$ for every obligation $t$, with $B_t$ interpreted in the quotient.
4. $W(A\cap B)=W(A)+W(B)$ for all ideals $A,B$.

For (1) to (2), any constant contribution belongs to $W(P)$. Any contribution at singleton $e$ belongs to $W(J_e)$, because that singleton is pending at $J_e$. Thus every exact representation has its span contained in $G(I)$. The reverse containment was already shown. A canonical representer provides (2) to (1). For (2) to (3), evaluate at the ideal $J_{F_t}$. Every point outside this ideal lies above some $f\in F_t$. If $e\ge f$, then $J_f\subseteq J_e$, hence $D_e\subseteq D_f$. This proves $G(J_{F_t})=C+\sum_{f\in F_t}D_f$. For (3) to (2), any row pending at $I$ has $F_t\subseteq P\setminus I$, so its row space is included in $G(I)$. Finally, (1) implies (4) because an event is absent from the intersection exactly when absent from either input. For (4) to (2), write $I=\bigcap_{e\notin I}J_e$, with the empty meet giving $P$.

The row tests require only the $n+1$ canonical evaluations and finitely many linear containment tests. A rejected row has an explicit valid witness ideal $J_{F_t}$. Its omitted direction can be verified by a coefficient vector annihilating $G(J_{F_t})$ and evaluating nonzero on that direction. If hard constraints restrict attention to the principal ideal interval above some forced ideal $I_0$, remove $I_0$, discard already discharged obligations, and work with the induced residual poset. The argument concerns that interval. An arbitrary feasible subset needs a separate closure argument.

## Rank submodularity

Let $d(I)=\dim W(I)$. On an ideal lattice, two incomparable events $a,b$ may be simultaneously addable at $I$. Partition the pending row spans at $I$ into four groups according to whether their exit sets contain neither, only $a$, only $b$, or both. Quotient by the neither group. In the quotient let $U,V,X$ be the spans of the two singleton groups and the both group, respectively.

The diamond slack $d(I+a)+d(I+b)-d(I)-d(I+a+b)$ is

$$
\dim(U\cap V)-\bigl[\dim(U+V+X)-\dim(U+V)\bigr].
$$

This is the dimension identity for $U,V$, because $X$ is discharged by either individual event. The first term measures redundant singleton evidence. The second measures independent evidence simultaneously discharged by either member of the pair.

Rank is submodular exactly when every such diamond slack is nonnegative. Necessity is immediate by choosing the two adjoining ideals as the submodular pair. For sufficiency, fix $I\subseteq J$ and an event $a\notin J$ addable at $I$. Grow $I$ to $J$ in an order respecting prerequisites. Event $a$ stays addable and any step in the growth chain forms a diamond with $a$. The diamond inequalities telescope to show that the marginal of adding $a$ at $I$ is at least its marginal at $J$. Then enumerate $A\setminus B$ in an order respecting prerequisites. Add this sequence simultaneously to $A\cap B$ and to $B$, using the marginal comparison at each step. Summing yields the pair inequality for arbitrary $A,B$. For a supplied chain partition of width $w$ with lengths $\ell_i$, at most $\prod_i(\ell_i+1)$ ideals and at most $\binom{w}{2}$ diamonds at each ideal suffice.

Exact singleton representation implies rank submodularity. The converse fails: on two incomparable events, let the two singleton pending spaces equal a line $U$ and let the both-exit row span an independent line $X$. The diamond slack is one minus one, hence zero, while $X$ fails the exact singleton containment test. If the singleton rows are empty, the independent both-exit row alone yields negative slack.

## Monotone optimizer bounds

If $d$ is submodular, an additive event price $c$ and multiplier $\lambda\ge 0$ give a submodular objective $c(I)+\lambda d(I)$. Its minimizers are a sublattice. For $\lambda\le\mu$, let $A,B$ be minimizers at these multipliers. Antitonicity gives $d(A\cup B)-d(B)\le 0$, and submodularity gives $d(A\cap B)-d(A)+d(A\cup B)-d(B)\le 0$. Therefore the sum of the two objective values cannot increase by replacing $A,B$ with $A\cap B,A\cup B$, in that order. By separate optimality both new arguments are individually optimal. Consequently the least and greatest optimizers are each increasing chains as the multiplier increases. Each chain has at most $n+1$ different ideals for $n$ remaining events.

## Reproduction and scope

Run `python3 check.py` with Python 3.10 or later and compare standard output to `results.json`. The checker enumerates pairs of distinct single-row obligations on all naturally labeled three-event prerequisite edge sets, using every zero or one-row prior evidence possibility over $\mathbb F_2^2$. Different edge sets can describe the same order. The remaining cases use a fixed seed and include hand-checked controls. Counts describe synthetic arithmetic models and test executions. They do not measure time savings or characterize any hardware deployment.

Linear implication is standard dual linear algebra, analogous to the target observability criterion in Montanari et al., PNAS 119(1), e2113750119 (2022), <https://doi.org/10.1073/pnas.2113750119>. Lattice submodularity and the monotonicity framework are established, including Topkis, Operations Research 26(2), 305–321 (1978), <https://doi.org/10.1287/opre.26.2.305>, and Fujishige and Tomizawa, JORSJ 26(4), 309–318 (1983), <https://doi.org/10.15807/jorsj.26.309>. The gate-conditioned canonical representation, rowwise equivalence, and exact overlap-versus-interaction diamond diagnostic are the specific application. Their practical significance depends on a realistic upstream-bound arithmetic fixture demonstrating reuse, explicit treatment of provenance, and fair counts for constrained measurement groups.
