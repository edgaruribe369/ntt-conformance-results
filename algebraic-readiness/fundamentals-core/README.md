# Forced prerequisites from the coefficient support of migration certificates

A mathematical supplement for defensive cryptographic migration
planning. No cryptographic primitives are modified, and no external
services or deployed systems are tested.

## Model

Let E be a finite poset of atomic, monotone update events. A possible
gate is an order ideal H: whenever e is in H, all of its prerequisites
are in H. For each local policy observation, the previous finite
reachability result gives an exit set F for its reachable phase tuple.
The tuple cannot occur after the gate H precisely when H meets F.
Here all row sets refer to reachable observations of the specified
policy and identity; they are not an inventory or testing substitute.

Let K be the family of exit sets for hard failed (or otherwise
strictly blocked) rows, and U an indexed family of remaining unknown
rows F_t. A gate is **admissible** when it is an ideal meeting every
F in K. Admissible does not mean certified: every missed unknown row
must still have a confirmed successful matching test. Let G be this
family of admissible gates.

For nonnegative per-row evidence penalties d_t and signed additive
event costs c_e, the abstract conditional planning objective is

    f(H) = sum_{e in H} c_e + sum_{t : H ∩ F_t = empty} d_t.

Nonnegative original costs are common; permitting signed additive
costs does not change the theorem. Signed evidence penalties are not
permitted. A zero-priced unknown is still a separate observation
obligation; its zero price excludes it from the *objective curvature*
analysis, not from certification.

Let ↓f denote the **inclusive** downset of f and ↑e its inclusive upset.
An empty hard row makes the model infeasible; a hard policy with no rows
is vacuously satisfied. A nonempty U row may be replaced by its poset
minimal antichain for the purpose of checking whether an ideal hits it:
if H contains a nonminimal member, it contains a minimal predecessor in
the row. An empty unknown row is missed by every gate.

## Theorem 1: forced core, its explicit formula, and coefficients

If any hard row is empty, G is empty. Otherwise G is nonempty (E itself
is admissible). Define the forced prerequisite core

    C = ⋃_{F in K} (⋂_{f in F} ↓f).

The empty union is empty. Then

    C = ⋂_{H in G} H.

In particular C is an ideal, though it need not be an admissible gate.

**Proof.** Suppose e belongs to C. Some hard row F has e in the downset
of every one of its elements. An admissible gate H contains at least
one f in that row, hence contains its predecessor e. Therefore e is in
every admissible gate.

Conversely if e is outside C, for every hard row F there is f in F with
e not in ↓f. Equivalently, f does not belong to ↑e. The complement
E minus ↑e is an ideal: every predecessor of an element not above e is
also not above e. It intersects every hard row by the preceding
argument, so it is admissible and excludes e. Thus e does not belong
to the intersection of admissible gates. This proves the formula.
Each downset and their unions/intersections are ideals, so C is an
ideal. QED.

Consider the multilinear gate/evidence polynomial over Q:

    R(x,z) = Σ_{H in G} x^H · z^( {t : H ∩ F_t = empty} ).

The variables x_e index events, and z_t index distinct observation
obligations. The coefficient of every represented monomial is one,
because different gates have different x-supports regardless of their
evidence supports. The x-support of each coefficient identifies the
gate, and its z-support identifies the remaining tests. After setting
z=1, the surviving monomials still have coefficient one.

For a nonempty G, the monomial gcd (with unit rational coefficient) of
the monomials of R(x,1) is precisely x^C. Indeed its exponent in x_e
is the minimum of the corresponding exponents, hence one exactly if
all admissible gates contain e. Equivalently,

    e in C  iff  R(x,1)|_{x_e=0} is the zero polynomial
             iff  R(1,...,1,0,1,...; z=1) = 0,

where the zero coordinate is e's. The second equivalence follows from
the nonnegative coefficients; it would not hold for arbitrary signed
polynomials or cancellation modulo a finite characteristic. If G is
empty, none of these gcd/forced-event interpretations is applicable:
the model is infeasible, not a requirement to do every event.

The inclusion-minimal x-supports of R(x,1) are the inclusion-minimal
admissible gate ideals, not the minimal certified gates when unknowns
remain. The gcd itself need not occur as a monomial of R(x,1); testing
this presence is the next theorem.

### Incremental receipts

When a specific unknown row t receives a confirmed pass, set z_t=1
and remove its independent observation obligation; the set G and C
stay unchanged. When a confirmed failure is recorded, set z_t=0 and
move F_t to K, excluding precisely gates that miss F_t. For a
nonempty row F_t the new core is

    C_new = C ∪ (⋂_{f in F_t} ↓f).

If F_t is empty, no admissible gate remains. If a model was already
infeasible, further hard constraints cannot restore feasibility.
These are exact polynomial specializations and exact incremental
core identities for a fixed poset and evidence identity. Revisions
of the poset, test matrix or prior receipts require reconstructing
the applicable model. A forecast or pending test is not a receipt.

The core is computable from ordinary prerequisite reachability, row
intersections, and a union across hard rows; it need not enumerate
ideals or expand R. It marks unavoidable prerequisites, not
necessarily sufficient prerequisites.

## Theorem 2: the full hard-domain boundary

Suppose no hard row is empty. The following are equivalent:

1. C is admissible.
2. G is closed under intersections.
3. G is precisely the ideals H containing C, a principal upper
   interval in the ideal lattice.
4. The gcd monomial x^C itself occurs in R(x,1).

**Proof.** G is always closed under union and is finite. If it is
closed under pairwise intersection, it contains its own intersection
C. If C is admissible, every ideal containing C is admissible,
because meeting each hard row is monotone in inclusion; every
admissible ideal contains C by Theorem 1. This principal interval
is closed under intersections. Statement (4) holds precisely
when C is among the admissible x-supports. QED.

When (1) fails, there is a compact obstruction witness: choose the
maximal ideals E\↑e omitting each noncore event e in turn. All these
ideals are admissible by Theorem 1. Their total intersection is C.
Start with E and intersect these ideals in succession. The first
nonadmissible intersection is the meet of two admissible ideals A,B.
This witness can be generated with a polynomial number of set
operations and checked just by predecessor closure and the hard rows.

For example on two incomparable events a,b, a single hard row {a,b}
has C = empty, admissible gates {a}, {b}, {a,b}, and nonadmissible
meet {a}∩{b}. Add the hard row {a}, and C={a} is now admissible;
the multi-exit row is redundant. The stronger recognition theorem
therefore does not require every hard exit antichain to be a singleton.

## Theorem 3: exact extended-value graph-cut representability

Define the objective g on **all** event subsets by

    g(H) = f(H) when H is admissible, and +infinity otherwise.

Assume G is nonempty, all d_t >= 0, and costs finite. A graph-cut
representation means g(H) is an additive constant plus the minimum
s-t cut cost over optional auxiliary bits, with event e on the
source side exactly when e is in H, and hard infinite-capacity arcs
permitted. There is such an exact pointwise representation if and
only if both conditions hold:

* C is admissible;
* every positive-penalty, nonempty unknown exit antichain not
  already hit by C is a singleton.

The boundary concerns this precise representation, not the ability
to solve a particular optimum by branching, a different encoding,
or another combinatorial algorithm.

**Proof of necessity, hard domain.** A directed nonnegative
capacity cut function is submodular. This holds with hard arcs
interpreted as extended-value constraints: union and intersection
of two finite hard-arc-respecting cuts also respect every hard arc.
Partial minimization over auxiliary bits preserves the inequality.
Specifically take minimizing source sets for event assignments A,B;
their union and intersection are allowed auxiliary choices for
A∪B and A∩B. Their cut values bound the minimized values from above.
The cut inequality therefore gives

    g(A)+g(B) >= g(A∪B)+g(A∩B).

In particular the finite domain must be intersection and union
closed. Theorem 2 shows C must be admissible.

**Proof of necessity, cost.** On the principal interval of ideals
containing C, define m_F(H)=1 if H misses F, zero otherwise. This
indicator is supermodular: if both A and B miss F, both their union
and intersection miss it; if exactly one hits, their union hits
and intersection misses; if both hit, their union hits and their
intersection may miss. In all four cases

    m_F(A)+m_F(B) <= m_F(A∪B)+m_F(A∩B).

Event costs are modular even if signed. Nonnegative evidence
penalties preserve supermodularity on the interval.

Now suppose a positive-penalty surviving reduced unknown row contains
distinct minima a,b, hence incomparable. Set A=C∪↓a, B=C∪↓b. Both
belong to the admissible interval and meet the row. Its intersection
A∩B misses every row minimum: C misses the row, and no row minimum
can lie in both ↓a and ↓b because the minima are incomparable. The
miss indicator has strictly positive supermodularity gap on this
pair, contributing d_t>0 to f(A∪B)+f(A∩B)-f(A)-f(B).
Other row terms contribute nonnegative gaps and the additive event
term contributes zero. Thus f (and g on these feasible assignments)
violates submodularity. No pointwise graph-cut representation of
the stated form exists.

**Proof of sufficiency.** C is admissible, so impose its inclusion
by hard source-to-event arcs. For all prerequisite edges p≺e impose
a hard directed e-to-p arc. These arcs enforce precisely the domain.
Rows hit by C contribute zero, zero penalties contribute nothing,
empty unknown rows contribute constants, and each remaining
singleton-minimum row {e} contributes d_t(1-h_e). Define

    w_e = c_e - sum of d_t for surviving singleton rows {e},
    k = sum of d_t for all surviving rows (including empty rows).

On the domain, f(H)=k+sum_{e in H} w_e. For positive signed weight
w_e add an e-to-sink arc of capacity w_e; for negative weight add
a source-to-e arc of capacity -w_e. The resulting cut energy plus
k+sum_{w_e<0}w_e equals g(H) exactly at every H. This extended graph
uses no auxiliaries. QED.

The Python solver uses integer finite capacities. Replacing hard
capacities with M=1+∑|w_e| is sufficient for finding an optimum:
some feasible gate exists and its finite cut value is at most
∑|w_e|, whereas any hard violation incurs at least M. This sentinel
does not literally represent +infinity pointwise, although the
unviolated assignments and their soft costs are exact. A larger
absolute-capacity bound is valid; a bound using signed sums is not.

If a negative evidence penalty is allowed, the supermodularity
argument can fail (take incomparable a,b, unknown row {a,b}, weight
-1, zero event costs). Therefore the code rejects negative evidence
penalties. Zero-priced tests cannot be silently treated as passed:
if strict certification is desired, include all unresolved rows
among the hard blocks instead of prices.

## Reproduce and independently test the structural boundary

Run in this directory using Python 3.9+ (standard library only):

    python3 -B check.py > repeat.json
    cmp repeat.json results.json

The planner computes downsets, intersections, reduced row minima,
obstruction witnesses, and a fresh exact integer max-flow when the
cut condition holds. It never needs to enumerate ideals. The
independent checker enumerates feasible ideals using the original
predecessor incidence and hard rows; it does not use the planner's
closure or reduced-row decision procedure for the oracle.

The deterministic test output covers:

* 2,086 exhaustive models: all edge subsets oriented within the
  canonical event order for 0–3 events, all subsets of possible hard
  rows. Unknown rows and costs in these models are seeded, not exhaustive.
* 860 additional seeded models of 0–7 events, and 10 application-level
  controls plus a negative-penalty rejection test.
* Across 2,956 tested models: 1,223 infeasible, 336 nonlattice feasible
  domains, 132 feasible-domain strict-supermodular instances, and
  1,265 exact cut-representable instances.
* 6,087 checks of individual forced coefficient evaluations and
  2,956 comparisons against the direct Boolean-sum factorization;
  signed x,z values are included in these evaluation checks.
* 43,566 pairs of admissible ideals checked for objective curvature,
  and 15,042 all-assignment checks of hard-cut domain and feasible
  pointwise cost equality for the constructed cut model. Min-cut
  objectives are also compared to independent exhaustive minima.
* 4,488 actual pass/fail receipt-specialization and incremental-core
  comparisons, not a statistical simulation of test outcomes.

These are exact synthetic mathematical cases, not hardware,
cryptographic interoperability, production deployment or
performance measurements. The checker verifies witnesses rather
than trying to enumerate every possible auxiliary graph.

## Prior art and contribution boundary

The model-set intersection condition is classical in propositional
Horn logic (e.g. Dechter and Pearl, 1992, Appendix A). Partial
minimization of submodular functions and graph-representability
are established mathematics (Bach, 2013; Kolmogorov and Zabih,
2004). The signed-weight closure-to-cut construction is classical
(Picard, 1976). The derivation of an explicit forced-core formula
for the given gate/exit model, its coefficient interpretation,
incremental receipt rule and exact recognition criterion are this
supplement's application-specific structural results. They do not
claim priority over generalized Horn, closure, graph-cut, or
model-counting techniques.

* R. Dechter and J. Pearl, *Structure identification in relational
  data*, Artificial Intelligence (1992).
  https://escholarship.org/uc/item/3322j7rv
* F. Bach, *Learning with Submodular Functions: A Convex Optimization
  Perspective*, Foundations and Trends in Machine Learning (2013).
  https://doi.org/10.1561/2200000039
* V. Kolmogorov and R. Zabih, *What energy functions can be
  minimized via graph cuts?*, IEEE TPAMI (2004).
  https://doi.org/10.1109/TPAMI.2004.1262177
* J.-C. Picard, *Maximal Closure of a Graph and Applications to
  Combinatorial Problems*, Management Science (1976).
  https://doi.org/10.1287/mnsc.22.11.1268

The original code files are MIT licensed; this README is research
documentation and does not alter the terms of any cited works.
