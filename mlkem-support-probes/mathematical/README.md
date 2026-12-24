# Common minimum-probe certificates for explicitly supported arithmetic

**Technical proof and specification-level validation supplement.**  
Original implementation and independent proof derivation for public field arithmetic conformance.
This is a conditional proof of functional agreement, not assurance of cryptographic security.

## Problem and exact statement

Let F be a finite field of cardinality q, x in F^n, and let the difference
between a candidate arithmetic map and its public reference have m coordinate
functions r_o(x). A separately established structural promise says

r_o(x) = sum_{alpha in S_o} c_{o,alpha} x^alpha,

where each finite S_o contains distinct vectors of nonnegative exponents.
The coefficients may vary independently across coordinates and monomials.
Set s_o = |S_o|, D = max_o s_o (zero for the empty family),
d_{oj} = max_{alpha in S_o} alpha_j (zero for empty S_o), and
B_j = sum_o d_{oj}.

**Theorem.** If q > B_j for every j, there exist D common vector evaluations
x^(1), ..., x^(D) such that agreement at these points implies r_o is the
zero formal polynomial for all o. They can be generated deterministically
without knowledge of the residual coefficients. In this coefficient class,
D evaluations are also necessary in the worst case for deterministic
zero-error identity verification even if the input points are selected
adaptively after observing the outputs.

A common vector evaluation provides every output coordinate at one chosen
input. The statement counts evaluations, not scalar outputs, wall-clock
time, bytes, security margins, or support-validation cost.

### Proof

Fix one family of points P_r with r points. For output o let
E_o(P_r) have entry x^(i)^alpha in row i and column alpha. The evaluations
of r_o are E_o c_o. Thus a rank-s_o matrix forces c_o=0 if the observed
residual evaluations are all zero.

Assume some output o has rank less than s_o at step r. Select a nonzero
null vector v_o of E_o(P_r). Given that all monomials in S_o are distinct,
f_o(x)=sum_{alpha in S_o} v_{o,alpha} x^alpha is a nonzero polynomial.
For each such active output choose one vector. It is enough to choose a
single next point where every active f_o is nonzero, since E_o's next row
will have nonzero scalar product with v_o, whereas its old row span has
scalar product zero. Each active matrix then gains exactly one rank.

Fix coordinates in order. Suppose partial specialization left all active
f_o as nonzero polynomials in the remaining variables. View each as a
polynomial in the later variables with coefficients in F[x_j], at least
one such coefficient being nonzero of degree at most d_{oj}. At most
d_{oj} values of x_j can make that coefficient zero; hence at most d_{oj}
values can make the entire specialization zero. The union of all active
bad-value sets has cardinality at most B_j. The strict premise q>B_j
therefore ensures a field element outside the union. Deterministically
try any B_j+1 distinct field elements, retaining the first keeping all
active polynomials nonzero, then repeat at the next coordinate. At the
end all active f_o evaluate nonzero to establish the rank increment.
Initially every rank is 0 and after each iteration it equals min(r,s_o),
so exactly D rounds suffice. For D=0, the statement is vacuous.

For necessity, run any deterministic tester on the all-zero residual
vector. If it stops after r<D vector queries on that transcript, choose o
with s_o=D. The r x D evaluation matrix of its realized points has
nontrivial kernel. Choose one nonzero vector therein and define a residual
supported only in this output. The transcript stays identical by induction
even under adaptation; the tester must make the same accept decision for
a nonzero polynomial. The strict field premise also ensures every exponent
is less than q, so a nonzero such polynomial cannot vanish as a function
on F^n (prove by successively applying the univariate root bound to one
variable and its polynomial coefficients). Therefore this is also a
lower bound for functional equality, not merely formal equality.

The algorithm as implemented uses row-reduction and literal partial
specialization of sparse polynomials. Its field-operation work is
polynomial in the explicit support-list size, n, m, D and coordinate degree
bounds B_j (with fast exponentiation for evaluations), not uniformly
polynomial in log B_j. The Python implementation uses prime fields only;
the theorem extends to arbitrary finite fields with exact field operations
and enumerated distinct elements. The sample Python routine validates prime
parameters by trial division; this extra check is not part of the stated
field-operation complexity.

### Why the field condition is sufficient, not necessary

If it fails, no conclusion follows about existence. A supplied probe set
still certifies the model precisely when every evaluation matrix has full
column rank. There may also be small fields where no common D-point set
can work despite individual output spaces being functionally independent.

Example: over F2 take four bilinear monomials a0*b0, a0*b1, a1*b0, a1*b1
and six outputs containing every two-element subset. D=2. Two shared probes
would yield four nonzero columns in F2^2 where every pair must be
independent. The projective line over F2 has only three nonzero directions.
Impossible. The independent brute-force test examined every ordered
pair of the 16 field inputs (256), and none met all six rank constraints;
12 out of 560 three-distinct-point designs met all constraints.

## Public ML-KEM NTT-domain multiplication specialization

FIPS 203 §4.3.1, Algorithms 11–12 describes 128 independent two-input
quadratic residue multiplications for q=3329 and n=256.
For each block i the field parameter is
gamma_i = 17^(2 BitRev_7(i) + 1) modulo 3329.

The two output polynomials are

    c0 = a0 b0 + gamma_i a1 b1
    c1 = a0 b1 + a1 b0.

With each output's support above separately established for the candidate
AND the reference, the largest support has size two. Choose two common
vector inputs by repeating the following local tuples across every block:

    (a0,a1 ; b0,b1) = (1,1 ; 1,1), (1,2 ; 1,3).

Even output's two feature rows are (1,1),(1,6), with determinant 5.
Odd output's rows are (1,1),(3,2), with determinant -1.
Both determinants are nonzero in F3329. Thus two full vector evaluations
suffice under the promise, and one cannot suffice in the unrestricted
independent two-coefficient class. The test uses public standard parameters,
computes all 128 gamma_i, independently obtains product and reduction via
schoolbook quadratic convolution, and compares 512 coordinates.

Probe-count baselines:
* 2 under the exact two-monomial-per-coordinate promise;
* 4 when block locality and bilinearity alone are known but all four
  within-block monomials permitted in each output;
* 65,536 when only general bilinearity on two length-256 input vectors is
  known, permitting every cross-input pair in each output.

The two-probe certificate saves 2x over the block-local bilinear class,
not a meaningful wall-clock claim. The 32,768x ratio against the
unstructured class changes the mathematical promise substantially and
must not be presented as an implementation-level acceleration. This cannot
establish NTT, inverse NTT, ML-KEM full implementation, arithmetic timing,
byte representation, or other properties.

## Public negacyclic multiplication specialization

For c=a*b modulo X^n+1 over F, each output k has support exactly
{a_i b_j : i+j = k mod n}. Coefficients are allowed independently for the
verification class. Fix b=(1,...,1), and take a=e_i for i=0,...,n-1.
The evaluation matrix for any output is the n-dimensional identity after
ordering its support by the first factor i. Thus n common probes are
necessary and sufficient even when the general field-size sufficient
condition fails. Relative to unrestricted bilinearity the probe count is
n rather than n^2, again subject to a stronger promise. The fixture checks
all 65,536 output coordinates at n=256 via independent schoolbook
convolution and the signed cyclic-shift expectation. These are exact local
model checks, not hardware or library performance comparisons.

## What a deployable certificate would additionally require

A support promise is not a fact established by successful evaluations.
The module includes a structural support checker for a narrow exact
field-arithmetic IR (variable, constant, +, -, * gates). Induction on gate
order establishes containment: leaves have known support, addition and
subtraction have support inside the operands' union, and multiplication
inside the operands' Minkowski sum. The checker ignores coefficient
cancellations safely; it refuses unsupported operations or oversized lists.
This gives a route to certificate production for transparent circuits.
A real executable also requires verified extraction or equivalence to this
IR, public parameters and input domain, an auditable reference, build
identity, and exact interpretation of reduction/Montgomery representations.
Branches, wrapping, range-specific integer behavior, and library ABI
behavior are not considered proven here. A practical rollout should fail
closed on missing structural evidence; ordinary KATs and protocol,
interoperability and constant-time tests remain complementary.

A compact audit record would bind a versioned digest of the structural
model and reference, support lists (or independently checkable derivation),
field definition, probe set, verified rank certificate, and public observed
outputs. Rank plus successful evaluation can then be rechecked without
trusting the planner. This design is not a signature scheme or succinct
proof system. Independent review of an actual linked binary is still needed.

## Arithmetic and Boolean complexity boundary

General polynomial identity testing is the problem of testing whether an
arbitrary arithmetic circuit computes the zero formal polynomial. Sparse
interpolation/hitting-set literature already treats restricted circuits and
sparsity efficiently; our simple argument addresses explicit simultaneous
known-support output spaces and exact probe count, not an advance to
general PIT. A small circuit can describe exponentially many monomials,
for example the product of (1+x_i) for i=1,...,n has 2^n terms. Thus
extracting individual support lists may be exponentially expensive even
when degree and circuit size are polynomial. VP and VNP describe
polynomial families of bounded degree and arithmetic circuit complexity;
their separation was a major longstanding question; November 2026 reported Lean-formalized separations are discussed in the paper and have not been independently checked here. This is distinct from P versus NP (Boolean decision language classes). Nothing here establishes a complexity separation.

## Reproduction and validation

Run using Python 3.9+ from this directory:

    python test_probes.py

No third-party package, randomness from the OS, or network access is
needed. Output JSON contains exact test counts. The independent small-field
brute-force checker tests the coefficient kernel directly (instead of the
planner's row-reduction). Random support families are seeded, synthetic.
The ML-KEM and negacyclic checks use real standardized mathematical
parameters and a local reference realization, not a validated production
implementation or external traffic. No claim of a new cryptographic primitive.

## Prior art / primary sources

* NIST. *Module-Lattice-Based Key-Encapsulation Mechanism Standard*,
  FIPS 203, August 2024, §4.3.1, Algorithms 11–12.
  https://doi.org/10.6028/NIST.FIPS.203
  https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.203.pdf
* M. Ben-Or and P. Tiwari. A deterministic algorithm for sparse multivariate
  polynomial interpolation. STOC 1988. Sparse interpolation is direct
  conceptual prior art.
  https://doi.org/10.1145/62212.62241
* A. Klivans and D. Spielman. Randomness efficient identity testing of
  multivariate polynomials. STOC 2001.
  https://doi.org/10.1145/380752.380801
  https://cs-www.cs.yale.edu/homes/spielman/Research/zeroTest.html
* R. Zippel. Probabilistic algorithms for sparse polynomials. EUROSAM 1979.
  https://doi.org/10.1007/3-540-09519-5_73
* J. T. Schwartz. Fast probabilistic algorithms for verification of
  polynomial identities. JACM 27(4), 1980.
  https://doi.org/10.1145/322217.322225
* A. Wigderson. Mathematics and Computation, Princeton University Press,
  2019 (public draft chapter on Valiant’s arithmetic classes).
  https://www.math.ias.edu/files/Book-online-Aug0619.pdf

These works plus elementary interpolation/rank theory caution against claiming a novel fundamental PIT theorem. The companion preprint and parent fixture add a pinned OpenSSL source-level support and canonical arithmetic proof, actual compiled fragment checks, and a fair two-versus-four vector probe comparison. Full executable-level support equivalence, hardware validation and runtime gains remain unestablished.
