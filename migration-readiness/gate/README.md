# Independent finite validation: monotone readiness gates

## Reproduction

Python 3, standard library only. Run from this directory:

```sh
python3 gate_oracle.py > repeat.json
cmp repeat.json results.json
```

The randomized cases use deterministic seed 20261224. The validation compares the theorem against a separate exhaustive ideal-enumeration oracle on synthetic policy tables. This is not a measurement of cryptography or deployed systems. No networking, third-party code, external compute, probing, or cryptographic primitive is used.

## Mathematical statements and proofs

Let `P` be a finite partially ordered set of atomic rollout events. Each component moves through a sequence of locally ordered phases, initially phase 0. Global prefix states are ideals (downward-closed subsets) of `P`. Conversely, any such ideal can be realized as the first block of a linear extension: independently topologically sort the ideal and its complement, then concatenate; downward closure precludes a reverse cross-edge.

A local phase tuple `t` specifies phases of a subset of components. Let `L_t` contain the most recent enter event in each specified component, unless the phase is the initial phase. Let `F_t` contain the next exit event in each specified component, unless the phase is terminal. A global ideal realizes `t` exactly when it contains `L_t` and avoids `F_t`, since each local sequence is a chain. Such an ideal exists exactly when `down(L_t)` avoids `F_t`: necessity by downward closure, sufficiency by choosing that closure as the witness ideal. Reachability can thus be decided independently for every policy-table cell, without enumerating rollout schedules. Pairwise feasibility of the component phases implies joint feasibility in this model, since violation of the criterion always has a witness consisting of a single enter event and a single exit event (including the possibility that they belong to the same component, where chain consistency excludes violation).

Now let `H` be an ideal of prerequisite events. A readiness gate permits a claim once all of `H` is complete, and does not change the rollout order or transition feasibility. For an already reachable tuple `t`, there is a post-gate ideal realizing it if and only if `H ∩ F_t` is empty. Necessity follows because any post-gate ideal contains `H` and realization must avoid `F_t`; sufficiency follows by choosing `H ∪ down(L_t)`, an ideal that contains all prerequisites and enter events and avoids all exits. Consequently, exact universal readiness is equivalent to `H` hitting the exit set of every reachable forbidden tuple. An empty exit set for a reachable forbidden tuple is a terminal blocker: no gate exists. For a policy that treats untested cells as unknown, strictly certified gates must also hit the exit sets of reachable unknown tuples. Ignoring unknowns gives only an optimistic bound, not certification.

With additive nonnegative event costs `c_e`, the exact minimum-cost prerequisite set solves:

- introduce Boolean `x_e` for all events;
- enforce `x_e <= x_p` whenever `p` is a direct prerequisite of `e`;
- enforce `sum(x_e for e in F_t) >= 1` for every reachable prohibited tuple;
- minimize `sum(c_e*x_e)`.

These conditions describe exactly the sound prerequisite ideals, so the optimum is exact for the stated cost model. The same method can independently gate confidentiality and authentication requirements. It is not a claim about monetary cost, elapsed time, security proofs of implementations, or algorithm hardness. A policy matrix must be sourced from verified local interoperability tests and standards-compliant criteria. A cryptographically authentic TLS 1.3 session using hybrid key exchange alone does not certify post-quantum authentication; the authentication policy must check separately.

## Relation to prior research

The characterization of prefix states by ideals and detecting global predicates is longstanding; see Stoller (1997) and Garg's predicate detection companion. This work should not claim invention of that theory. Related distributed-upgrade safety work includes Ajmani/Liskov/Shrira (2006), and consistent network policy rollout work includes Reitblatt et al. (2012). The proposed contribution is a specific defensive crypto-migration gate construction, using test-derived, category-specific readiness tables, exact blocker exit sets and prerequisite minimization; the prior-art review is not exhaustive and does not establish publication priority. NIST IR 8547 (final October 2026), updated CSWP 39 (June 2026), RFC 10024, and RFC 9954 ground the migration urgency and hybrid TLS configuration context. See `references.bib`.

## Assumptions and limitations

The model covers finite, acyclic, monotone event histories with accurately specified dependencies, instantaneous atomic transitions, stable policy results for each local phase tuple, and a gate that merely enables reporting (no feedback effects). Retries, rollbacks, per-session in-flight state, clocks, uncertain topology, unmodeled services, capacity and packet-level changes require additional state and/or separate tests. A local interoperability pass provides evidence only for the exact tested configuration and policy definition. All policy labels in this independent experiment are synthetic; the results quantify logical agreement, not cryptographic safety or real-world deployment performance.
