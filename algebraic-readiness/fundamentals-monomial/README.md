# Monomial ideals of minimal prerequisite certificates

Edgar Uribe · Mathematical supplement.

Let P=(E,≤) be the finite event poset, D(f) its inclusive downset,
and K the hard exit sets of reachable failed or strictly held scoped
observations. An admissible gate H is an order ideal meeting every
F in K. Use the commutative ring Q[x_e : e in E] and squarefree
monomial d_f = product_{e in D(f)} x_e. Define

    I_F = (d_f : f in F)
    J_K = intersection_{F in K} I_F.

The empty row generates the zero ideal; an empty hard family has
unit intersection. These are formal variables, not cryptographic secrets.

**Theorem 1 (representation and frontier).** For an event ideal H,
x^H belongs to J_K iff H is admissible. The unique minimal generating
antichain of J_K consists exactly of monomials of inclusion-minimal
admissible event ideals.

Proof. Membership in I_F means divisibility by some d_f, equivalent
on event ideals to f in H for some f in F. Intersection over rows gives
the first claim. Intersection of two monomial ideals is generated
by the pairwise least common multiples: a monomial belongs to both
iff some generator from each divides it, iff their lcm divides it.
Induct on the rows. Each resulting lcm is squarefree with support
the union of downsets, hence an event ideal. Delete generators divisible
by another; remaining supports are precisely the inclusion-minimal
admissible ideals, since every admissible support contains some generator.
QED.

**Incremental consequence.** A confirmed failure with exit set F
updates the frontier G to Min_subset {H ∪ D(f): H in G, f in F}.
Empty F gives infeasibility. A confirmed pass leaves the hard ideal
unchanged. Holding all unknowns strictly means adding their rows.
Removing/revoking evidence may require reconstructing the frontier.
A minimal admissible gate is not certified while pending tests exist.

For nonzero J_K its monomial GCD is x^C, where C is the intersection
of all admissible gates, since every admissible gate contains a
minimal one. J_K is principal iff C itself is admissible. This is
the hard-domain part of the exact graph-cut boundary; residual
positive unknown-cost antichains still need to be considered.

**Theorem 2 (local minimality witness).** An admissible ideal H is
inclusion-minimal iff for every maximal event e in H a hard row F
exists with H ∩ F = {e}.

Proof. Removing a maximal event leaves an ideal. If no row is uniquely
hit by e, removal preserves feasibility. Conversely any proper
subideal G of H omits a maximal event e of H: choose an element of H
outside G and extend upwards to a maximal element (downward closure
precludes any greater event in G). Its witness row is missed by G.
QED.

This certificate lists one hard-row identifier per maximal event plus
the ordinary feasibility and order-ideal checks. Minimality is not
minimum weighted cost: unknown penalties can favor additional events.

## Reproduction

monomial.py encodes squarefree supports by bitsets (lcm=union,
divisibility=subset). The algorithm generates lcms and prunes supersets.
The frontier can be exponentially large, so no general polynomial
complexity or runtime improvement is claimed. Monomial-ideal
intersections and minimal generators are classical commutative algebra
(Cox, Little, O'Shea, *Ideals, Varieties, and Algorithms*, 4th ed.,
Springer 2015, DOI 10.1007/978-3-319-16721-3). The minimal transversal-ideal enumeration problem is also established: Defrain, Nourine and Uno, *On the dualization in distributive lattices and related problems*, Discrete Applied Mathematics (2021), DOI 10.1016/j.dam.2021.04.018. The application here is test-derived cryptographic readiness and locally checkable minimal gate supports, not a new general enumeration problem.

    python3 -B check.py > repeat.json
    cmp results.json repeat.json
    python3 -B replay_frontier.py > replay-repeat.json 2> replay-repeat.log
    cmp replay.json replay-repeat.json
    cmp replay.log replay-repeat.log

The first test independently enumerates complete event subsets and
directly checks order-ideal membership, hard rows, minimality and
incremental row updates. 1,200 seeded models, 30,819 membership/minimality
comparisons, 1,190 maximal-event witnesses, 4,894 incremental updates
and three controls matched.

The measured-input replay uses the already availability-safe 40-event
physical poset built from 14 selected public manifest edges and the
earlier OpenSSL fixture response table. Its independent oracle finds
each local tuple's maximum continuation by enumerating 7,727 legal
phase vectors per axis and combines row-reachability bitmaps. For
minimality it checks each legal one-stage decrement on either axis,
independent of exit-set/lcm calculations. All 12 profiles agree:

| Modeled mask | Optimistic minimal gates | Strict minimal gates |
|---:|---:|---:|
| 0% | 1 | 1 |
| 5% | 1 | 48 |
| 10% | 2 | 9 |
| 20% | 10 | 0 |
| 25% | 21 | 0 |
| 50% | 26 | 0 |

The largest optimistic model has 2,285,120 feasible gates but only
26 minimal generators, a compact exact frontier for this model,
not a general compactness theorem or measured speedup. Zero strict
generators at 20% and above means strict certification is impossible
under that evidence snapshot (a missing terminal obligation).
Masks, costs, and TLS assignments to the dependency graph are modeled.
No production rollout, vulnerability discovery, or cryptanalysis.
