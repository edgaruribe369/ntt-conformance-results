# Selective Erasure Thresholds for Random Stabilizer Codes
@ Edgar Uribe
@ Research preprint | 31 December 2026

## Abstract
We study the fewest optional sites that must remain erased for a specified logical loss to persist, on one uniformly random stabilizer code. A common coordinate model turns the problem into a support minimum over representatives of logical subspaces. We obtain an exact count-generating function and a Gaussian limit with a common covariance representation. For the first nonzero loss, the Gaussian maximum has as many independent coordinates as there are physical lines outside the local stabilizer. A coherent loss instead scans nondegenerate planes, whose limiting counts are generally correlated.

## 1. Setup
Fix a prime p. Choose a uniform isotropic stabilizer label space S in the symplectic Pauli space on n prime-dimensional qudits. Fix an envelope E of e sites, a core E0 inside it, and d = |E minus E0| optional sites. The exterior has f = n - e sites. The core remains erased. For each J of optional sites, E0 together with J is the erased support. The choice of J is made for the same code throughout.

For the envelope write H = S-perp intersect W_E, where W_E is the supported Pauli space, and A = S intersect W_E. Then A lies in the radical of H. The quotient L = H/A is the lost logical space. Let i = dim A and c = dim L, and denote by Omega the alternating form on the raw space H and by Omega-bar the induced form on L. An erased-space restriction of rank at least two entails loss of a coherent qudit. A one-dimensional lost space has zero form and gives a shared classical coordinate [1].

Relative generalized symplectic weights are established [2,3]. Random classical minimum-distance laws include independent-binomial approximations in a different scaling [4]. In this paper the minimum is restricted to one physical envelope and fixed core; the common stabilizer form distinguishes classical loss from loss of a coherent coordinate. Random-circuit erasure thresholds and geometry-selected loss masks are related settings [5,6].

We use the earlier conditional coordinate model [7]. Given a feasible envelope profile, identify H and A with an abstract flagged space of dimension i+c. On each optional site j, let G_j be an independent uniform linear map from H to F_p^2. In that model the lost space for optional erasure set J is

> L_J = (ker G_{outside J} + A) / A.                            (1)

The kernel means all rows belonging to omitted optional sites. The common form is retained on every such subspace. By [7, Eq. (3)], the error of this replacement is at most p^(2(i+c)-2|E0|)/(p^2-1) in total variation, conditional on the profile. In the fixed-logical-size limit, [7, Eq. (4)] controls the full family with its limiting envelope profile. In the growing-logical critical window [8, Thm. 1] gives the whole-family error directly, with i=0 and envelope dimension governed by the rectangular nullity law. Every statistic below is calculated in the coordinate model unless a transfer bound is stated.

## 2. Exact support minima and finite counts
For a subspace U of H let N_U count optional sites at which G_j kills all of U. Let a lift of a logical r-space mean an r-subspace U of H disjoint from A, projected onto that logical space. Choose a family of logical r-spaces and let B consist of all their transverse lifts. Define D_B as the smallest number of optional erased sites whose lost space contains one of the allowed logical spaces. Then

> D_B = d - max_(U in B) N_U.                                   (2)

In particular, take all transverse r-spaces for the first loss of r logical dimensions, or just the transverse two-planes on which Omega is nondegenerate for the first coherent loss. If the family is empty, define D_B = infinity.

Indeed a logical subspace contained in (1) has a linear section through the kernel, by lifting a basis. Its image is disjoint from A, because projection is injective on that section. For a particular lift, exactly the sites where its coordinates are nonzero must remain erased. Conversely erasing those sites supports that lift. There are p^(ir) times [c choose r]_p transverse r-spaces: for each logical r-space, fix one section into H, then add any linear map into A. Here [c choose r]_p is the Gaussian coefficient counting r-subspaces.

For any finite family F of raw subspaces, the full count-generating polynomial is the d-th power of the following one-site polynomial, with t=i+c:

> p^(-2t) sum_K [prod_(j=0 to b-1) (p^2-p^j)] prod_(U in F, U subset K) z_U,
> where b=codim K and the sum is over b at most 2.               (3)

The empty product is one. For a fixed kernel K the admissible maps are the injections from H/K to F_p^2. Each contributes the monomial for those U it kills. Independent sites give the power d. This identity does not presume joint independence of the counts.

## 3. A common Gaussian field
Put r_U=dim U and q_U=p^(-2r_U). For each fixed raw space H and finite family, the centered count vector (N_U-d*q_U)/sqrt(d) converges to a centered Gaussian vector Z_U with

> Cov(Z_U,Z_W) = q_U*q_W*(p^(2 dim(U intersect W))-1).            (4)

Each site kills both U and W exactly when it kills their sum. This event has probability p^(-2 dim(U+W)), giving (4) by the multivariate central limit theorem. A simultaneous realization, including families of different dimensions, is

> Z_U = q_U*(sqrt(p^2-1) sum_(line l in U) X_l
>          + sqrt((p^2-1)(p^2-p)) sum_(plane P in U) Y_P).        (5)

All displayed X and Y variables are independent standard normals. To prove (5), count nonzero ordered pairs in (U intersect W)^2 by span dimension. A fixed line supports p^2-1 pairs that span it. A fixed plane supports (p^2-1)(p^2-p) ordered bases. This gives the covariance in (4), hence identifies the Gaussian law also for singular covariance. By (2), the centered support improvement for each dimension-r family is the maximum of its corresponding Gaussian coordinates.

### First nonzero loss
Put q=p^(-2), v=q*(1-q), and M=p^i*(p^c-1)/(p-1). With c positive the normalized improvement Z=(d*(1-q)-D_1)/sqrt(d*v) has limiting CDF Phi(t)^M at threshold t. Here Phi is the standard normal CDF. Distinct lines are independent in the Gaussian limit by (4). In fact at finite d any pair of line counts is independent binomial: at a single site the evaluations on two independent line generators are independent uniform vectors. This does not imply joint finite independence.

Bentkus's convex-set Berry-Esseen bound [9] bounds the approximation error for the maximum CDF by 400*M^(7/4)/sqrt(d*v). The standardized one-site vector Y has identity covariance, E||Y||^2=M, and ||Y||<=sqrt(M/v), so E||Y||^3<=M^(3/2)/sqrt(v). The maximum events are intersections of half spaces. Define the improvement to be minus infinity when c=0. In the growing-logical critical window the limiting law is the mixture using the rectangular dimension law of [8], with i=0. Its CDF error is at most the whole-family total variation error from [8] plus 400*E[M^(7/4)]/sqrt(d*v). The expectation is finite because the dimension law has quadratic exponential tails. In the fixed-logical regime the same statement uses the profile law of [10] and the whole-family bound in [7, Eq. (4)]. Here c<=2k and the law of i has quadratic exponential tails at fixed logical size k and fixed block-size difference. Thus both regimes admit a quantitative mixture approximation when d grows and the relevant coordinate approximation error vanishes.

A unique maximizing line ensures that every minimum-cardinality erased set exhibiting nonzero loss has logical dimension one. In fact each logical line in its lost space has some representative line supported on that erased set. Every such representative would have the same minimum support size and therefore be another optimizing lift. Distinct logical lines would force a tie. For a pair of eligible lines the tie probability is at most the largest mass of Bin(d,q), by pairwise independence. This mass is O_p(d^(-1/2)): Fourier inversion and |1-q+q exp(it)|^d <= exp(-2*d*v*sin(t/2)^2) give the bound by integrating a Gaussian on [-pi,pi]. Summing over line pairs proves uniqueness with probability 1-O_p(M^2/sqrt(d)) for fixed profile. Averaging under either endpoint law keeps a finite coefficient. This contrasts with a prescribed erasure order, where a first loss can have dimension two with positive limiting probability [8].

## 4. Worked classical and coherent examples
For p=2 and a fixed one-dimensional quotient, with one marked stabilizer line i=1 there are two eligible physical lines, rather than one when i=0. The two zero-site counts are exactly independent Bin(d,1/4) in the model. At d=2 the minimum D_1 has probabilities (31,144,81)/256 for values (0,1,2). Without the local stabilizer they are (16,96,144)/256. In the Gaussian scale the two cases give respective CDFs Phi(t)^2 and Phi(t). This effect comes from having different representatives for the same logical line.

For p=2, i=0 and c=2, a site map is zero with probability 1/16, has a specified kernel line with probability 3/16, or is invertible with probability 6/16. The three-variable one-site polynomial is (z1*z2*z3+3*(z1+z2+z3)+6)/16. For d=2 the exact probabilities of D_1=0,1,2 are (46,174,36)/256. For example the probability of finding some singleton erasure with logical loss is 55/64, whereas loss for a prespecified singleton has probability 5/8.

For each fixed profile admitting both a line and a nondegenerate plane, the best coherent-loss support is larger than the first nonzero-loss support by d*(p^(-2)-p^(-4))+O_P(sqrt(d)). This follows from the means and joint Gaussian limit in (4), since each family is finite. The maximizing two-plane need not be nondegenerate.

For i=0, c=3 and a form of rank two, there are p^2 nondegenerate planes and p+1 planes containing the radical. Distinct planes meet in one line. Their standardized Gaussian correlation by (4) is rho=1/(p^2+1). Thus for the coherent threshold, with independent standard normals, the standardized max can be written as sqrt(rho)*Z0 plus sqrt(1-rho) times the maximum of p^2 normals. The commuting threshold uses the same Z0 but an independent maximum of p+1 different normals. The unique Gaussian winner is nondegenerate with probability p^2/(p^2+p+1). Further, at every finite d the dimensions alone have full GL invariance: if the maximizing plane is chosen uniformly among ties using only coordinates, its marginal is uniform across all planes, so the mark of that chosen plane is nondegenerate with exactly this probability. In the binary model this is 4/7. With two optional sites, a nondegenerate pair can be supported on at most one of them with probability 1-(51/64)^2=1495/4096. Indeed one site kills a nondegenerate plane when its map is zero or has rank one and one of the four allowed kernels, giving (1+4*3)/64.

Conditional on feasible planes and fixed profile, the optimal coherent support fraction tends to 1-p^(-4), whereas the first nonzero support fraction tends to 1-p^(-2). These are ensemble calculations for specified cores and optional sites. They require neither a geometrical lattice nor measured hardware data.

## References

[1] S. Y. Looi and R. B. Griffiths. Tripartite entanglement in qudit stabilizer states and application in quantum error correction. Phys. Rev. A 84, 052306 (2011). DOI 10.1103/PhysRevA.84.052306.
[2] V. K. Wei. Generalized Hamming weights for linear codes. IEEE Trans. Inf. Theory 37, 1412-1418 (1991). DOI 10.1109/18.133259.
[3] R. Matsumoto. Classical access structures of ramp secret sharing based on quantum stabilizer codes. Quantum Inf. Process. 19, 9 (2020). DOI 10.1007/s11128-019-2503-3.
[4] J. Hao, H. Huang, G. V. Livshyts and K. Tikhomirov. Distribution of the minimum distance of random linear codes. IEEE Trans. Inf. Theory 68, 6388-6401 (2022). DOI 10.1109/TIT.2022.3170341.
[5] M. J. Gullans et al. Quantum coding with low-depth random circuits. Phys. Rev. X 11, 031066 (2021). DOI 10.1103/PhysRevX.11.031066.
[6] K. Cho, I. Sohn, Y. Hwang and J. Bang. Logical entanglement deviation as a geometric diagnostic for quantum error correction. arXiv:2611.38642 (2026).
[7] E. Uribe. Conditioned Joint Erasure Laws with Local Stabilizers. Research preprint (2026), edgaruribe369/ntt-conformance-results, commit 085dbb6e79cbd1062880718c06dcc1b88439fc4f.
[8] E. Uribe. Joint Erasure Laws for Overlapping Stabilizer Supports. Research preprint (2026), edgaruribe369/ntt-conformance-results, commit a71c80ffe4cd2177d039bfb50bae8f3a507fbb28.
[9] V. Bentkus. On the dependence of the Berry-Esseen bound on dimension. J. Statist. Plann. Inference 113, 385-402 (2003). DOI 10.1016/S0378-3758(02)00094-0.
[10] E. Uribe. Erasure Routing at Fixed Logical Dimension in Random Stabilizer Codes. Research preprint (2026), edgaruribe369/ntt-conformance-results, commit d622c13669b0e0a0c45c5f54a964af709038ea2c.
