# Universal precedence certificates for mixed-version migration

**Edgar Uribe · Original source code (MIT).** This folder proves and tests an
abstract defensive readiness contract. It is not a deployment system, a
cryptographic impossibility proof, a scanner, or a claim of security of a
particular implementation. Each matrix cell is classified under an explicit
policy and its exact tested artifact/configuration identity. Missing/unknown
required evidence is a hold, not a successful test.

## Model

Component i has states 0,...,m_i-1, entered sequentially. Event e(i,k), k>0,
atomically commits stage k. All required events eventually happen, subject
to a finite directed acyclic precedence graph G containing each component's
chain. No rollback or optional stages. Every predecessor completes before a
successor starts; other completion orders may vary arbitrarily. Initial
state is the empty event prefix and final state the entire event set.

A dependency cell (i,a;j,b) is forbidden if the declared readiness policy
rejects component i at stage a and component j at stage b. Policy dimensions
can include availability, a specified KEM/confidentiality property, an
authentication property, or another independently justified local requirement.
A successful hybrid TLS key exchange does not prove quantum-resistant
authentication, application data protection on another hop, forward
secrecy, correct key lifecycle, or inventory completeness.

For a stage a, enter(i,a) = e(i,a) if a>0, otherwise a fictitious bottom
sentinel; exit(i,a) = e(i,a+1) if a<m_i-1, otherwise a fictitious top sentinel.
There is no valid real edge from top to entry or from exit to bottom.

## Theorem 1 — exact universal-safety test

A pair of stages (i,a;j,b), i != j, can coexist at some prefix of some
topological order of G if and only if neither of these strict precedences
is implied by G:

    exit(i,a) < enter(j,b)
    exit(j,b) < enter(i,a)

Interpret either clause containing a missing boundary event as false.

**Proof.** Topological prefixes of a finite DAG are precisely its order
ideals: every prefix is predecessor-closed, and an ideal can be ordered first
followed by its complement. If an ideal realizes both stages, it includes
their real entry events and excludes their real exits. An implied orientation
above contradicts this. Conversely consider the downward closure of the two
real entry events (zero, one, or two). Each component's own exit is strictly
after its entry and not in its own entry closure. Each real cross-entry
cannot include the opposite exit in its closure by the hypothesized
absence of both cross precedences. The ideal therefore contains the
entries and excludes the exits, realizes the pair, and extends to a full
topological order. Boundary cases are covered by omitting absent entries
and exits. QED.

Consequently every topological order of G is safe at all prefixes exactly
when every forbidden cell has at least one valid orientation implied by G.
The theorem covers an arbitrary graph of tested dependency pairs and any
number of stages, not merely three migration stages. It is exact for a
conjunctive local contract; if a policy depends on three or more components,
hidden state, timing, an end-to-end property not factorable into the
declared predicates, or an unmodeled service path, this pairwise theorem alone
does not establish that policy. Unary requirements must hold at every
required stage; if any mandatory stage is individually forbidden, no
ordering can make the rollout satisfy that unary requirement.

**Atomic groups.** If events from different components are truly committed
as one externally atomic group, quotient those events to one node and use
non-strict reachability (equality is allowed) in the orientation test. No
intermediate state in such a group is externally observable by assumption.
The same order-ideal proof applies. If two consecutive transitions of a
single component are in the same group, the intermediate stage has no
observable interval and must be removed explicitly. Merely scheduling two
independent events close together or at the same timestamp is not atomicity.
The released solver models independent real events, not atomic groups.

## Theorem 2 — least critical-path robust rollout

Let each real event have a positive integer duration w(e), all dependencies
mean predecessor completion before successor starts, and execution
resources be unlimited. For a candidate strict precedence relation H, its
earliest possible makespan equals the maximum weighted length of a chain,
computed by the longest-path recurrence

    F(v) = w(v) + max_{u <_H v} F(u),    max empty = 0.

This lower bound follows by induction along every chain. Starting each
event at the maximum predecessor finish time attains it with unlimited
resources. Extra delays cannot invalidate universal safety but may exceed
the makespan.

Search from the mandatory precedence DAG. For an unresolved forbidden
cell, branch on its valid orientations, adding exit-before-entry and
maintaining transitive closure. Eliminate cycle branches and branches
whose current critical-path lower bound cannot improve the incumbent.
When every clause is resolved, report that universally safe DAG.

**Exactness.** Every returned leaf is safe by Theorem 1. Conversely, let
H be any universally safe extension of the mandatory graph. At each branch
there is an orientation implied by H, by Theorem 1. Choosing it cannot
introduce a cycle since all chosen edges lie in H's strict transitive
closure. The recursively constructed relation stays a subrelation of H;
a finite number of branches resolves all forbidden cells. Its critical
path cannot exceed H's (any chain in a subrelation is a chain in H).
An incumbent-pruned branch cannot improve the objective, since adding
precedence only adds chains. Thus the minimum found across the finite
branch tree is exactly the least makespan among universal-safe DAG
extensions. With no objective, any such safe extension exists iff some
safe serial rollout exists: every safe DAG has a safe topological order and
a safe serial rollout can be made a total-order DAG.

The search is exponential in the number of unresolved binary clauses in
the worst case (the release uses transitive-closure memoization and a
current critical-path lower bound). No polynomial-time or distributed-system
liveness claim is made. Durations are model inputs, not measured rollout
timings. A different objective such as machine capacity, risk, planned
rollback, deadline under bounded outages, or controlled non-monotone
changes needs its own model.

## Sharp controls

* Every dependency individually can have a safe schedule yet their required
  precedences form a cycle. Three binary components A, B, C, with constraints
  B before A, C before B, and A before C, give an infeasible contract.
* If both intermediate mixed states (A new/B old and A old/B new) are
  forbidden for two binary components, independent asynchronous transitions
  are impossible even though initial and final states pass. A truly atomic
  composite update is a separate possible model, not a timing workaround.
* With no added requirements, three independent one-step unit-duration
  upgrades have a one-unit model critical path. A dependency forcing one
  to precede another requires two units.
* Initial-initial and final-final forbidden combinations are unfixable by
  precedence. A constant component's state is present throughout.

## Run

Python 3.10+ (standard library only):

    python -B test_order.py > fresh.json
    diff -u test-results.json fresh.json

The tests check reachable stage vectors by direct product enumeration and
predecessor-closed membership rather than the analytical disjunction.
An independent DP enumerates feasible parallel unit-duration batches and
checks every subset of commits in a batch (arbitrary order). For small
weighted cases, an integer completion-time enumeration builds all
finish-before-start edges directly and checks the reachable stage vectors.
These oracles independently establish both feasibility and optimum objective
on their finite input families. They do not certify the evidence source or
production systems.

## API

`Rollout(stages, forbidden, base=(), durations=None).solve()`.
Stage counts include stage zero. A forbidden cell is tuple (i,a,j,b)
with i<j; a precedence edge is ((i,a),(j,b)), where a,b>0 are entered stage
indices. The result's `edges` is a transitive reduction of the final
DAG, `critical_path` is a positive integer (or 0 for no events),
`explored` counts explored unique relations, and `infeasible` means
the finite mathematical contract has no safe asynchronous DAG extension.
The caller must supply validated compatibility cells and policy requirements.

Only original code is MIT licensed. All experiments here use hypothetical
stage policies, not production rollout records, errors, or outages.

## Theorem 3 — exact missing-test burden at a migration horizon

Separate required cells with known failing evidence F and unknown/missing
evidence U; all other required cells must be affirmatively approved by the
declared evidence policy. An unknown cell is not approved. For a precedence
DAG H, Theorem 1 identifies precisely the set

    R(H) = { c in U : neither valid orientation of c is implied by H }.

For a given H, an unknown cell in R(H) occurs along at least one possible
completion prefix. To produce a universal certificate, it therefore needs
an approved result (or a revised model/order). An unknown cell outside R(H)
is unreachable under H's constraints. Under a complete pairwise-factorized
policy and one independent test obligation per cell, testing R(H) is the
necessary and sufficient remaining *obligation roster*: all results must
actually be approved for the model certificate to pass. No test outcome
is assumed, and a failed result requires restaging/replanning.

Fix a model makespan limit L≥0. Among strict DAG extensions H that exclude
every F cell and have critical path at most L, the exact pending evidence
objective with nonnegative integer per-cell observation costs p(c) is

    minimize ( sum_{c in R(H)} p(c), critical_path(H) )

lexicographically. The solver branches on failed cells as before. For each
reachable unknown it branches on either valid exclusion orientation, or
a pending-test mark. A marked cell is committed to remaining reachable;
later implied orientation excluding a marked cell is rejected. This is not
a restriction on an optimum: for any candidate DAG H, follow an implied
orientation whenever H excludes the cell, and mark otherwise. All partial
relations stay subrelations of H, and no marked cell can be excluded by
them. At a completed leaf its marked set is exactly R(H'). Its price is
no more than the chosen H's price (indeed the same set in this guided
branch), and its critical path no larger. Each completed leaf is an
admissible candidate. Pruning a cycle, a longer-than-L critical path, a
contradicted mark, or a branch with a lower-bound objective no better than
the incumbent is therefore exact. The tree is finite. This proves the
objective is attained or the model has no such DAG.

A pending result with cost >0 (or even a zero-cost nonempty roster) is
**not** a successful readiness certificate. The release assumes an
approved result could be observed but does not assert that it will. If a
result fails, move that cell into F, recompute, and only admit a verified
zero-pending plan; add stages or revise a valid policy if the resulting
problem has no feasible DAG. If the object is to decide feasibility
regardless of test outcome, missing cells are held as failures in
Theorem 2, not optimistically treated as passes. Costs are model quantities;
a single run that covers multiple distinct obligations needs a separate
cost-sharing model.

Sharp two-component example: safe initial/final cells, both mixed cells
unknown, unit event durations. With horizon 1, both independent upgrades
must be allowed to overlap, requiring both unknown cells. Horizon 2
permits enforcing one order; only one mixed cell can occur and requires
testing. Initial/final unknowns cannot be eliminated by a precedence
schedule. Thus certification workload and parallelism can have a real
trade-off within a declared model.

Run the independently exhaustive DAG oracle (enumerates small optional
edge subsets, filters cycles, computes critical path by direct topological
removal, and determines all reachable cells by stage-vector enumeration):

    python -B test_pending.py > pending-fresh.json
    diff -u pending-results.json pending-fresh.json

API: `plan_pending(stages, failed, unknown, horizon, base=(), durations=None,
prices=None)`; `prices` optional dict covers unknown cells exactly. Return
`EvidenceResult` with `edges`, `critical_path`, `pending`, `cost`,
`explored`, `infeasible`. Use nonempty `pending` only to prioritize
actual test work, never to authorize a rollout. A cell can be missing in
multiple required dimensions; this abstraction prices the bundle of
observations for that cell. Every cell/identity must be version-pinned and
retested when its assumptions change.

## Workflow-tuple extension

More generally let a forbidden cell specify stages of k distinct
components (k≥1), not merely a pair. Its simultaneous occurrence is
possible iff *no* real exit of a specified stage strictly precedes the
real entry of another specified stage. The proof is again the downward
closure of all real entry events; an included exit must precede some
entry and cannot precede its own. Thus exclusion is a finite disjunction
of at most k(k−1) orientations. The exact branching proof applies with
this clause size. A unary forbidden mandatory stage has an empty clause
and is impossible to order away.

The tuple predicate must be supplied by the relevant workflow evidence or
a justified contract, not inferred from successful component-pair tests.
Full global requirements can be represented by forbidding whole-system
tuples, potentially exponentially many. For example, forbidding all three
components in their middle stage can require a new ordering even when
each pair of middle stages is separately allowed. Three 3-stage components
with unit transitions and that central triple forbidden need critical path
4 (versus 2 with no requirements).

`hypercells.HyperRollout(stages, forbidden, base=(), durations=None)`
takes each forbidden cell as `((component,stage),...)` and shares the
original exact solver. Independent direct-state tests:

    python -B test_hypercells.py > hypercell-fresh.json
    diff -u hypercell-results.json hypercell-fresh.json

This code does not perform workflow cryptographic tests; all hypercells in
the tests are modeled policy controls.
