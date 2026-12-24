# Technical derivations and initial checks: The algebra of prerequisite and evidence costs

**Scope.** Defensive crypto-agility planning, not cryptanalysis, cryptographic hardness, or a claim to separate complexity classes. Companion to the migration-readiness model. This is a modeling/algorithm contribution and has not yet been externally peer reviewed. The refined theorem and independent checks are in ../fundamentals-core/.

## Model

A finite event poset P describes monotone atomic migration actions, with every state an ideal H. A test row t specifies a simultaneous local-version tuple and its exit set F_t. Retain only reachable rows (enter-event closure must avoid the exits). The previous gate theorem means that t remains realizable after gate H exactly when H ∩ F_t is empty. A known failing row must be hit (excluded); an unknown row can be hit or tested and passed before certification. A known passing row requires neither. All rows are for a specified policy, e.g. hybrid key establishment, authentication, or availability; do not combine them without defining what passes. Each unknown row has its own independent test outcome and stated positive cost. A test's result is not presumed to be a pass. Until successful results arrive, optimized plans are conditional and a strict readiness decision must still treat untested results as unknown.

Each exit set can be reduced to its P-minimal elements: a gate hits the original set iff it hits its minimal antichain, since ideals contain every predecessor. Empty known-failure exit sets make the model infeasible; empty unknown exit sets require evidence no matter what gate is selected.

## The joint gate/evidence polynomial

For a fixed topology and test matrix define over Q

    R(x,z) = Σ_{H ideal, H hits all known failures} (∏_{e∈H} x_e) · (∏_{t unknown, H∩F_t=∅} z_t).

Every monomial has a unique event support, hence identifies a specific gate. Its evidence support is exactly the set of unknown checks still necessary to certify that gate. Coefficients are nonnegative, and over Q the absence of any monomial is not hidden by field cancellation.

Several operational queries are specializations of the same polynomial:

* x = 1 and z = 1: number of gates not contradicted by known failures, an optimistic bound.
* x = 1 and z = 0: number of gates certified by known evidence alone, a strict count.
* Set z_t = 1 after a confirmed successful result; set z_t = 0 after failed result or to conservatively exclude untested rows. The resulting polynomial encodes exactly the gates supported by those receipts.
* Setting all other variables to one, ∂R/∂z_t counts gates whose certification depends on t; analogous derivatives with respect to distinct z variables count conjunctions of dependencies. This is a count of model alternatives, not the probability the test passes.
* Treat event and evidence variables as separate indeterminates to retain exact gate choice and evidence tradeoffs. Under nonnegative integer costs, substituting x_e = u^(c_e), z_t = v^(d_t) represents a joint cost histogram. Its support gives achievable pairs, whose nondominated subset is the Pareto frontier; its coefficients count gates. This specialization may create degree greater than polynomial when costs are binary encoded, so the classification below applies to the original multilinear R, not arbitrary high-degree weighted substitutions.

### Algebraic complexity statement

Valiant's VP denotes polynomial-degree polynomial families computed by polynomial-size arithmetic circuits. VNP consists of polynomial families given by exponential Boolean sums of polynomial-size arithmetic-circuit families. Valiant's VP versus VNP is algebraic, distinct from the classical Millennium P versus NP problem. In November 2026 Anthropic and OpenAI posted reported VP ≠ VNP proofs with Lean formalizations; we did not independently check those proofs. See the paper’s current primary references and its comparison with graph state sums. We claim neither a separation nor cryptographic consequences from one.

Fix a family of instances with n events, polynomially many tests, and explicitly encoded prerequisite edges and exit sets. Let h_e be Boolean variables indicating membership. Define a product of factors:

* unary x factor: 1 - h_e + h_e x_e;
* prerequisite (p ≤ e): 1 - h_e(1-h_p);
* known failure t: 1 - ∏_{e∈F_t}(1-h_e);
* unknown t: 1 + (z_t-1)∏_{e∈F_t}(1-h_e).

The product is in VP because the factor expression has polynomial size and degree in the instance encoding. Empty products are one. On any Boolean h, its value is the desired monomial if h is admissible, zero otherwise. Sum over Boolean h to obtain R, placing the family in VNP. This is a direct application of Valiant's definition, not a new VNP membership method or completeness claim.

For evaluation, use factor tables with entries from {0,1,x_e,z_t} and eliminate h variables by multiplying the involved tables and summing the eliminated bit. This computes R exactly by finite distributivity, and defines a monotone arithmetic circuit without expanding its monomials. If the elimination width (largest bucket-union scope minus one, equivalently maximum output scope size) is w and the original factor count is s, the construction uses O((s+n)2^(w+1)) arithmetic operations. Each factor is consumed once by a bucket, and each bucket contributes two products per assignment plus addition. For families admitting w=O(log(s+n)), the circuit size is polynomial, so R lies in VP. This is standard bucket elimination and arithmetic-circuit compilation (Dechter, Darwiche). A constructive certificate is the input scopes, factor values defined by local test semantics, elimination order and sequence of table contractions; a separate verifier checks each local gate identity symbolically by checking its inputs and operations. No new proof-system guarantee is claimed; recent CPOG systems provide significantly stronger formally verified model-counting technology and should be credited.

## A graph-cut boundary for joint gate/evidence planning

Let c_e ≥ 0 be event costs and d_t > 0 per-row evidence costs, all additive estimates. For any feasible H, minimize

    f(H) = Σ_{e∈H} c_e + Σ_{unknown t : H∩F_t = ∅} d_t.

This selects prerequisites and an explicit test budget, assuming successful reports; after tests, failed rows become hard constraints and the plan must be recomputed. It does not compare actual calendar dates or test latencies unless such costs are justified externally.

**Exact min-cut boundary theorem.** Suppose all known failures have singleton minimal exit sets, and H0 is the ideal generated by their mandatory exits. (An empty known failed row is infeasible and excluded from the premise.) On ideals H⊇H0, f is supermodular: f(A)+f(B) ≤ f(A∪B)+f(A∩B). It is modular and submodular *if and only if* every nonempty unknown exit set not already hit by H0 has a singleton minimal antichain. Ignore zero-penalty rows if permitted.

Proof. Each row-miss indicator has the inequality: if neither ideal hits it, both union and intersection miss it; if exactly one hits it, union hits and intersection misses; if both hit, union hits while intersection may miss. Event costs are modular. When all reduced surviving unknown sets have size ≤1, every penalty is constant or of the form d_t(1-h_e), hence modular. Conversely take a surviving row with incomparable minimal exits a,b. The ideals H0∪↓a and H0∪↓b both hit it; their intersection cannot contain any minimal exit because minima form an antichain and H0 does not hit the row. Thus the row-miss inequality is strict, all other rows have nonnegative slack, and positivity rules out cancellation. □

In the modular case, add d_t to an objective constant and subtract d_t from the cost of its required exit; empty rows contribute only constants. The result is a signed-weight closure problem on P's ideals. Recover the minimum with an s-t minimum cut: negative weights use source arcs of magnitude -w, positive weights use arcs to sink of magnitude w, prerequisite arcs e→p and forced-event arcs source→e use capacity M exceeding the sum of absolute finite weights. Source-side event nodes identify the optimal ideal. The objective equals min-cut capacity plus the constants and the sum of negative weights. This is established maximal closure machinery (Picard 1976).

The strict-inequality witness also shows that general multi-minimum f cannot be represented exactly as the minimum of a graph-cut cost over auxiliary bits with event inclusion represented on the source side. A cut cost is submodular; minimizing over auxiliary bits preserves submodularity: combine minimizers for A and B, use their union and intersection as feasible aux assignments, and apply the cut inequality. This is a representability limit for one unconditioned encoding, not a complexity/hardness assertion.

### Exact vertex-cover conditioned solver

For general minimal antichains (known failures and unknowns), construct an undirected conflict graph on event vertices. Each exit antichain forms a clique. Let S be any vertex cover; it need not be smallest. For every assignment of inclusion bits to S, close included bits downward and excluded bits upward. Discard inconsistent assignments. For every exit row, remove already hit rows and discard impossible exits. Any remaining row has at most one possible exit: otherwise its two exits outside S would form an uncovered edge. Thus each branch is a closure/min-cut problem, with empty known failures impossible, empty unknowns charged, singleton known failures forced, singleton unknowns converted to signed weights. Additional forced events may make the closure infeasible; infinite capacities implement that condition.

Every ideal gives exactly one assignment to S, and each branch minimizes over the ideals matching its assignment. Taking the minimum of the branch optima returns the exact global optimum. The solver uses at most 2^|S| max-flow calls and polynomial preprocessing and per-branch construction, plus the chosen polynomial-time min-cut solver. In contrast with the single-unconditioned-cut boundary, a small conflict cover can handle arbitrarily many rows with incomparable minima. Parallel disjoint row subsystems and repeated exit patterns can further reduce preprocessing; a minimum cover is not needed for correctness.

## Independent finite checks and initial observations

Run `python3 verify.py > repeat.json && cmp repeat.json results.json` in this directory; Python 3 standard library only. Random DAGs have 3–8 events, with arbitrary exit-set inputs, costs, and positive penalties. We compare the proposed cover solver with exhaustive ideal enumeration and the elimination evaluator with explicit weighted enumeration. We directly test the modular/supermodular boundary on every pair in cases satisfying its premises. All checks passed; results are recorded in `results.json`.

A 120-event synthetic star has one known failure and 119 unknown rows whose two-element antichains share the same event. It has 3·2^118 feasible gates, but a one-vertex conflict cover. With stated costs (centre 301, other events 3, tests 5), the optimum is the centre event alone, total cost 301; exactly two cut calls suffice. Factor elimination at width 1 computes the gate count in 239 generated table rows. These are exact modeled counts, not speedups measured against a production cryptographic deployment. In particular this simple star is an illustrative favorable structure, not a representative industry topology.

## Prior art and remaining evidence

The key general ingredients are established: Valiant (1979) for algebraic complexity; Dechter (1999) for elimination/conditioning; Darwiche (2003) for arithmetic-circuit evaluation and differentiation; Picard (1976) for closure; Kolmogorov–Zabih (2004) for graph-cut representability; Bryant et al. (2025) for certified knowledge compilation. NIST IR 8547 and updated CSWP 39 supply urgency and crypto-agility rationale. The distinct proposal is the exact gate-and-evidence polynomial, exit-antichain recognition of when one cut is valid, and a conflict-cover reduction for this specific migration/test planning problem. No exhaustive prior-art claim. Public repo overlap checked in current README: NTT transform timing/recurrence, report recovery Paper 20, monitoring counters Papers 17–18, layout rank Paper 28. Those address a different information or timing problem and are not directly solving a joint prerequisite/evidence optimization.

The accompanying paper adds independently reviewed forced-core and representation theorems, public topology and measured TLS input replay, and explicit prior art. Further research should measure width and cover sizes on more documented architectures and evidence labor using defensible traces. A graph's min-cost gate based on an unverified policy table is not proof of security.
