# The complete evidence-price frontier in the single-cut migration model

Research supplement: exact rational parametric optimization for
defensive migration planning. No attack, cryptanalysis, live system,
or production performance experiment is conducted here.

## Setup

Let E be a finite prerequisite poset. A gate H is an order ideal;
hard rows constrain it to meet their exit sets. The forced-core
result of the preceding supplement identifies C, the intersection
of all admissible ideals. We assume the hard rows are jointly
feasible and C itself is admissible, so the admissible domain
G consists exactly of the ideals containing C. We further assume
that every positive-penalty unknown row not hit by C either has
empty exit set or has a singleton minimal exit antichain.

Let c(H)=∑_{e∈H}c_e and D(H)=∑_{t:H∩F_t=∅}d_t, where F_t are
the exit sets of unknown rows, d_t≥0, and c_e are finite additive
event costs (signed costs also allowed). The cost of unobserved
rows models conditional observation work; it is not a statement
that these rows will pass. Zero penalty is not a passing result.
All test and prerequisite definitions are fixed for the comparison.

Define f_λ(H)=c(H)+λD(H) for λ≥0. In the above single-cut regime
there are nonnegative numbers D_e and D0, independent of H, such
that

    D(H)=D0−∑_{e∈H}D_e   for H in G.

Indeed an unknown row already hit by C contributes zero; an empty
row contributes d_t constantly; a remaining row whose minimal
antichain is {e} contributes d_t(1−1_{e∈H}). A zero-priced row
contributes nothing to this optimization. Set D0 to the sum of
penalties over all surviving rows, and D_e to the sum of those
with unique minimum e. Then f_λ(H) has additive constant λD0
and modular event weights w_e(λ)=c_e−λD_e.

## Theorem 1: nested extremal gates and sharp bound

For each λ, the set of optimal admissible gates has a unique
inclusion-least member L_λ and a unique inclusion-greatest member
G_λ. For λ<μ,

    L_λ ⊆ L_μ,    G_λ ⊆ G_μ.

In particular each of these two chains has at most |E\C|+1
distinct members (at most |E|+1). The chains need not be equal
when there are ties.

**Proof.** The feasible domain is closed under union and
intersection. Modularity gives
f_λ(A)+f_λ(B)=f_λ(A∪B)+f_λ(A∩B) for any two feasible A,B.
If both are optimal, both terms on the right must attain the
same optimum. Taking the intersection or union of all optimal
gates yields the least and greatest optimal gates.

Let A be any optimal gate at λ and B any optimal gate at μ>λ.
Because w_e(μ)≤w_e(λ), direct cancellation gives

    f_λ(A∩B)+f_μ(A∪B)−f_λ(A)−f_μ(B)
      = ∑_{e∈A\B} [w_e(μ)−w_e(λ)] ≤ 0.

But each term on the left before subtracting the optima is bounded
below by the corresponding minimum, so equality holds and A∩B
is optimal at λ and A∪B optimal at μ. If A is the least optimum
at λ then A⊆A∩B, so A⊆B. If B is the greatest optimum at μ then
A∪B⊆B, so A⊆B. Apply this argument to the two least or the two
greatest optima respectively. Each strict inclusion introduces
at least one event outside the already forced core C, proving
the bound. QED.

The bound is attained even with no prerequisites: take n independent
events with costs c_e=e for e=1,...,n, and a singleton unknown row
of price 1 for each event. Event e enters the least optimum exactly
when λ>e, while it enters the greatest optimum when λ≥e.
There are n distinct breakpoints and n+1 distinct extremal gates.

### Exact cut oracle and rational breakpoints

Assume rational costs and penalties. A common positive-denominator
scaling of c and d makes both integral without changing optimal
gates or λ-breakpoints. Work in these scaled units. For rational
λ=a/b, b>0, use integer weights b c_e−a D_e and the closure cut
construction. Hard prerequisite and forced-core arcs receive the
finite sentinel M=1+∑|b c_e−a D_e|; as an admissible gate exists,
these arcs are never cut by a minimum cut. Each min-cut oracle
is exact for the requested λ.

From a maximum flow, the smallest source side of any minimum cut
is the residual set reachable from the source. The largest source
side is the complement of residual vertices from which the sink
is reachable. To see this, a min cut saturates every forward arc
and carries no net flow on reverse arcs across the cut; hence no
positive residual arc leaves its source side. Every min-cut source
side contains all source-reachable vertices and excludes those
that can reach the sink; both extreme residual sets are themselves
minimum cuts. Restricting to event vertices provides the extremal
gate oracles. This is standard maximum-flow/minimum-cut theory.

For any H, write its line as ℓ_H(λ)=c(H)+λD(H). Since D(H) is an
integer, let T=1+∑_e |c_e|. For every λ≥T, a gate with larger
pending cost than the minimum possible D has at least one more
unit of slope, and its event-cost advantage cannot exceed
∑|c_e|. Thus no such gate can minimize. The optimal family for
λ≥T consists of gates minimizing D and then c; the family is
constant for λ≥T.

An exact finite enumeration of the **least-optimal** frontier
uses the following crossing recursion on [0,T]:

1. Evaluate least optima A at l and B at r. If A=B, nestedness
   implies the least optimum is constant throughout.
2. Otherwise A⊂B. Their slopes satisfy D(A)>D(B). For if the
   slopes were equal, both optimal at different endpoints would
   imply equal intercepts, making A also optimal at r and
   contradicting leastness of B. Their unique crossing is
   τ=[c(B)−c(A)]/[D(A)−D(B)], with l≤τ<r. The first inequality
   follows from endpoint optimality; equality τ=r would make A
   optimal at r and contradict leastness of B.
3. Query the least optimum X at τ. If its value equals their
   common line value, A is optimal at τ; monotonicity and
   leastness then force X=A. Every competing line is no lower
   than A on [l,τ], since its affine difference is nonnegative
   at both endpoints, so A is the least optimum throughout.
   Similarly B is optimal on [τ,r]. For any interior point
   s∈(τ,r), a competing optimum at s must tie B's line
   identically on the interval: its line difference is affine,
   nonnegative through the interval and zero at an interior
   point. It is then optimal at r; leastness of B at r requires
   it to contain B. Therefore B is also the least optimum
   on (τ,r]. Record this jump at τ. The value exactly at the
   breakpoint belongs to the smaller (left) least gate.
4. If X's value is strictly smaller than the common line value,
   τ lies in the open interval (l,r), and X is distinct from
   both A and B. By nesting A⊂X⊂B. Solve [l,τ] and [τ,r]
   recursively using X as shared endpoint.

This procedure also handles a jump immediately after λ=0 (a free
event with positive evidence value). Every strict subdivision
discovers a previously unresolved intermediate member of the
nested chain. Every terminal unequal-endpoint interval records
one crossing. With k distinct least gates, the binary subdivision
has k−1 terminal jumps and at most k−2 strict internal splits.
Starting with two endpoint calls gives at most 2k−1 oracle
calls when k≥2, with two endpoint calls if k=1; caching eliminates
repeated queries. All arithmetic is integer or exact rational.
Thus O(|E\C|+1) minimum-cut oracle invocations suffice to recover
the complete least-gate frontier, without enumerating ideals
or all possible affine-line intersections.

This elementary crossing-based implementation is not presented
as a new general parametric-flow algorithm or as the best known
time bound. Gallo, Grigoriadis and Tarjan (1989) developed a
specialized parametric maximum-flow algorithm for an appropriate
class of monotone capacities. Our application follows this mature
algorithmic setting. The implementation here deliberately uses a
fresh Edmonds–Karp flow per λ and exact fractions for reproducibility.

## Theorem 2: general finite gate models, even outside one cut

The following facts do not require a principal domain, modular
D, or a cut representation. Assume only finitely many feasible
gates with finite c,D, and λ≥0. Write A optimal at λ and B
optimal at μ>λ. Then

    c(A)+λD(A) ≤ c(B)+λD(B),
    c(B)+μD(B) ≤ c(A)+μD(A).

Adding gives (μ−λ)(D(B)−D(A))≤0, so D(B)≤D(A).
The first inequality then gives c(B)−c(A)≥λ(D(A)−D(B))≥0.
Thus raising the evidence price never increases pending
evidence cost among chosen optimal gates and never decreases
their additive event cost, regardless of tie choices at
distinct λ values.

The optimal value V(λ)=min_H ℓ_H(λ) is the lower envelope of
finitely many affine functions. It is concave: for any λ,μ
and θ∈[0,1], each gate's line evaluated at θλ+(1−θ)μ is at
least θV(λ)+(1−θ)V(μ), so its minimum is too. It is piecewise
linear, rational at rational λ for rational costs, and its
breakpoints are among rational pairwise line crossings.
These general facts do not imply nested gate identities.

**Counterexample: nonnested unique optima.** Take independent
events a,b,c with additive costs (3,4,4), and four unknown
rows {a,b},{a,c},{b},{c} with penalties (4,4,2,2), no hard
requirements. At λ=1/2 the unique optimum is {a}, with event
cost 3 and pending cost 4 (objective 5). At λ=2 the unique
optimum is {b,c}, event cost 8 and pending cost 0 (objective 8).
Direct evaluation of all eight gates verifies uniqueness.
Although the evidence cost decreases and event cost increases,
the chosen sets are not nested. A policy planner must not
assume that increasing the value of evidence merely adds
prerequisites in a general multi-minimum model.

## Reproduction

    python3 -B check.py > repeat.json
    cmp repeat.json results.json

No dependencies beyond Python's standard library. The verifier
enumerates ideal candidates from explicit predecessor incidence,
computes all feasible event/evidence lines directly, considers
all distinct pairwise rational line intersections in the
stabilization interval plus all midpoint samples (and one value
beyond it), and compares both extremal min-cut solutions and
the entire predicted least frontier. It also tests the general
monotonic cost theorem independently on arbitrary nonempty
finite models and the explicit nonnested example. Zero λ,
zero costs, signed additive costs, zero event sets, a
breakpoint at zero, redundant hard rows and empty unknown rows
are included.

The n=120 independent sharpness fixture intentionally attains
the theoretical bound; it is a synthetic illustration, not
an observed architecture or migration optimization benchmark.
A large cut-representable frontier is not a substitute for
actual policy evidence. Neither the gate nor an optimized
frontier makes an untested row pass.

## Prior art

* G. Gallo, M. D. Grigoriadis, R. E. Tarjan, *A Fast Parametric
  Maximum Flow Algorithm and Applications*, SIAM Journal on
  Computing 18(1), 30–55 (1989).
  https://doi.org/10.1137/0218003
* J.-C. Picard, *Maximal Closure of a Graph and Applications to
  Combinatorial Problems*, Management Science (1976).
  https://doi.org/10.1287/mnsc.22.11.1268

The nesting and parametric-flow framework are established
mathematics. The contribution here is applying the exact boundary
of the gate/exit model to obtain a complete evidence-price
frontier, explicit sharp counts and a contrasting non-single-cut
example. No priority claim over general parametric optimization
or cryptographic security claim is made. The code is MIT licensed.
