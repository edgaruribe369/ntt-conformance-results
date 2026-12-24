# Two Probes, With a Proof

[Research preprint (PDF)](paper/Two-Probes-With-a-Proof.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [Citation](CITATION.cff)

Source-level sparse-support certificates for ML-KEM multiplication

**Edgar Uribe · Original test code MIT · December 24, 2026**

## Scope

This is a defensive functional-agreement fixture for one extracted public C arithmetic kernel, `scalar_mult`, from OpenSSL 3.5.10. The actual kernel, its reduction helpers, type, parameters and root table are copied unchanged from the pinned upstream source. They are compiled into a standalone test wrapper, **not** a linked OpenSSL binary. There are no keys, external connections, production systems, cryptanalysis or vulnerability claims. The original harness is MIT; the separately attributed upstream excerpts and notices retain Apache-2.0 terms.

Primary sources: [FIPS 203 §4.3.1, Algorithms 11–12](https://doi.org/10.6028/NIST.FIPS.203) and [OpenSSL source, commit 938b2b47eb2a7c2d12fd0f23aa14b560249883ca](https://github.com/openssl/openssl/blob/938b2b47eb2a7c2d12fd0f23aa14b560249883ca/crypto/ml_kem/ml_kem.c). The tag and pinned commit returned identical Git blob identifiers. `upstream/provenance.json` records exact source line ranges and Git blob IDs; the copied arithmetic ranges and constants were checked line-for-line against the pinned blobs. The full upstream LICENSE.txt, AUTHORS.md and ACKNOWLEDGEMENTS.md are retained.

## Source-level support proof

Use q=3329, degree 256, and canonical unsigned entries in [0,q-1] (the source's scalar invariant). Work with valid and disjoint scalar objects, with exactly 128 pairs per operand. The wrapper copies inputs to distinct C structs, requires valid 16/32-bit unsigned widths, 32-bit int/unsigned int promotions, two's-complement int representation and at least 32-bit size_t. It checks all input coefficients are already canonical. The source in this extraction uses canonical residues with Barrett reduction, not a Montgomery-domain representation.

### Reduction lemma

Let B=2^24, M=floor(B/q)=5039, delta=B-Mq=2385, and X=2(q-1)^2=22,151,168. Every call to the source's `reduce(uint32_t x)` inside the extracted multiplication has 0<=x<=X (proved below).

The code computes Q=floor(xM/B) and then r=x-Qq. Since

    0 <= x/q - xM/B = x*delta/(qB)
       <= 52,830,535,680 / 55,851,352,064 < 1,

Q is either floor(x/q) or one less. Consequently 0<=r<2q and r≡x mod q. No unintended overflow occurs: x<=22,151,168<2^32, xM<=111,619,735,552<2^64, Qq<=x<2^32, and r<2q=6658<2^16. The final conversion of r to the 16-bit argument of `reduce_once` is lossless.

For 0<=r<2q, the 16-bit converted value of r-q is 0..q-1 if r>=q, and 2^16-q..2^16-1 if r<q. Its high bit is exactly the indicator of r<q. Under the stated integer semantics the mask 0u-indicator, narrowed to uint16_t, equals 0x0000 or 0xffff. The two selected bit fields therefore return respectively r-q or r. This proves that the helper returns the unique canonical representative congruent to x modulo q. The unsigned narrowing of the negative difference in `reduce_once` is intentional and accounted for; no claim is made about arbitrary integer inputs outside the proof domain.

### Multiplication support

OpenSSL's unmodified multiplication loop reads exactly two entries from each input and one fixed root gamma_i per iteration, and writes exactly two outputs. Its root table contains 128 canonical entries; the test independently compares the entire table against

    gamma_i = pow(17, 2*BitRev7(i)+1, 3329).

The input and pointer assumptions ensure all reads and writes are within the arrays and that no other block contributes. Each input product is at most (q-1)^2; after the inner reduction the result is again canonical. The even expression's outer sum is therefore at most 2(q-1)^2 and so is the odd sum. No 32-bit sum or product overflows. The reduction lemma applies to every inner and outer call.

Over the field F3329, the canonical result for block i thus has the exact two-supported polynomial expressions

    c_even = a0*b0 + gamma_i*a1*b1,
    c_odd  = a0*b1 + a1*b0.

These independently agree with quadratic convolution modulo X^2-gamma_i in FIPS 203. This is a source-semantics proof for the stated canonical domain. Indeed, given those semantics and the root-table check, the source formulas already follow; the evaluations are a regression/conformance certificate under an independently justified support promise, not a substitute for that structural evidence.

We have not verified extraction/equivalence of the full production build, all GCC optimization translations, other platforms, hand-optimized implementations, scalar_mult_add, transformations in and out of the NTT representation, aliasing configurations, arbitrary representations, key operations, cryptographic security, or timing leakage. Finite successful evaluations cannot prove the compiled binary preserves the support promise.

## Fair comparison: vector evaluations, not runtime

A full-vector probe returns all 256 coordinates at once. Use the same two local four-tuples in every block:

    (a0,a1,b0,b1) = (1,1,1,1), (1,2,1,3).

For the even feature columns (a0b0,a1b1), the feature rows are (1,1),(1,6), determinant 5. For odd (a0b1,a1b0), they are (1,1),(3,2), determinant -1. Both are nonzero modulo 3329. Thus these two full-vector evaluations suffice to test agreement for all 256 output coordinates **conditional on the two-support promise**; a single evaluation cannot distinguish arbitrary pairs of independent coefficients in that model. This lower bound refers to a family of unknown supported coefficient maps, not the known algebraic expression itself.

The fair broader block-local bilinear baseline uses four full-vector probes: all four products of basis vectors e0/e1 for each operand, repeated simultaneously across every block. Its four feature columns form the identity. It needs four evaluations when each output may contain all four local bilinear monomials with independent coefficients. Both designs are equally vectorized and compare every output. The reduction from four to two is a 50% reduction in evaluation count **because the verified promise is stronger**, not a measured 2x implementation acceleration. No time benchmark or performance claim is made, and neither count includes the source/support audit.

An abstract control demonstrates the boundary: the unrestricted bilinear residual a0*b0+a0*b1-2*a1*b0 vanishes on both two-point probes but gives residuals (1,1,3327,0) on the four basis probes. This is a mathematical model counterexample to using the two-probe scheme without the support proof, not a modified OpenSSL kernel or a reported vulnerability.

## Actual differential controls

Every test compares the extracted compiled C result to independent Python degree-two schoolbook convolution and field modulus, using standardized public gamma_i calculated by independently reversing seven-bit strings and modular exponentiation. The following all passed per build.

| Per build | Inputs/calls | Coordinates compared |
|---|---:|---:|
| Conditional two-probe | 2 full vectors | 512 |
| Four-probe block-local baseline | 4 full vectors | 1,024 |
| Exhaustive boundary alphabet | 625 full vectors | 160,000 |
| Seeded normalized vectors | 1,024 full vectors | 262,144 |
| Total multiplication | 1,655 full vectors | 423,680 |
| Root-table entries | 128 entries | 128 |
| reduce_once | 6,658 integer arguments | exhaustive |
| reduce | 22,151,169 integer arguments | exhaustive |

The boundary alphabet is {0,1,2,q-2,q-1}. Every one of its 5^4 tuples visits every block (80,000 local block cases), with inputs rotated across neighboring blocks in each vector. This is exhaustive only on that stated alphabet, not all q^4 tuples. The random-input control uses reproducible seed 20261224 and canonical coordinates. The helper tests separately compare every integer in each proven range against the independent C modulus operator.

Built and run locally on x86_64 GCC 14.2.0 (Debian 14.2.0-19) at -O0, -O2, and -O2 with undefined-behavior sanitizer. The same normalized test domains were checked at all three profiles, for 4,965 full-vector calls and 1,271,040 coordinate comparisons total, plus 66,453,507 reducer and 19,974 single-reducer argument checks. All results are identical; the UBSan execution reported no diagnostics on these inputs. These are repeated compiler profiles on one architecture/toolchain, **not independent hardware**. No constant-time or whole-library conclusion follows.

## Mathematical supplement

The mathematical/ directory contains the general common-probe theorem, small-field obstruction, synthetic exhaustive/seeded tests, and specification-level negacyclic and ML-KEM controls. These are separate from the C source-level measurements. Run sh test.sh from this project to validate both.

## Reproduce

Run `sh reproduce.sh` from this directory with a local GCC-compatible C compiler, UBSan support, and Python 3. Standard-library Python and local compiled code only. Temporary shared objects are removed on exit, and JSON outputs compared byte-for-byte to results.json. No network or package installation occurs. `--generate` emits a fresh result artifact instead of comparing. Revalidation is necessary if compiler, source, representation or harness changes.
