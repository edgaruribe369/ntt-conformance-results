# The same experts can receive different weights

Edgar Uribe

This synthetic study extends the [router release experiment](../README.md). [Close Calls](https://github.com/edgaruribe369/weight-lab/blob/80880297a23ac0ba36b73c5206d68ebc61e06800/papers/close-calls.pdf) studied changes in expert selection. [Where the Next Bit Should Go](https://github.com/edgaruribe369/weight-lab/blob/80880297a23ac0ba36b73c5206d68ebc61e06800/papers/next-bit.pdf) compared competing uses of a fixed storage budget. Here we ask how many additional router bytes protect the relative weights of the selected experts.

## A counterexample with three rows

Take weights $(1/32,-1/32,-1/4)$ in the first column and zero in the second. Use activation $(64,0)$. The reference scores are $(2,-2,-16)$. Rounding to the signed 4-bit grid of step $1/8$ yields $(0,0,-16)$. Both select the first two experts, even under any permitted row upgrades. Renormalizing softmax over these two changes the first expert's share from 98.20% to 50%. If the experts return 1 and 0, the output changes by 0.482.

## A bound that ignores common score shifts

Assume a fixed winner set $K$ and a unit-temperature softmax renormalized **only** over $K$. At the same activation $x$, let $p$ be the reference gate and $q$ the gate after adding score changes $\delta_i$. Let $D$ upper-bound $\max_i\delta_i-\min_i\delta_i$.

For $T_i=\exp(\delta_i-\min_j\delta_j)$, $R=\exp(D)$ and $\mu=\sum_i p_i T_i$, we have $1\le T_i\le R$ and $q_i=p_iT_i/\mu$. When $D=0$ the gates coincide. Otherwise the chord of $|t-\mu|$ on $[1,R]$ bounds it above by convexity. Taking expectations under $p$ gives

$$
\operatorname{TV}(p,q)=\frac{\mathbb E_p|T-\mu|}{2\mu}
\le\frac{(R-\mu)(\mu-1)}{\mu(R-1)}
\le\frac{\sqrt R-1}{\sqrt R+1}=\tanh(D/4).
$$

The last inequality uses $\mu+R/\mu\ge2\sqrt R$. Swapping the two scores $(0,D/2)$ attains equality. This is a sharp general inequality. A particular router can have a smaller worst-case TV.

If each expert returns the same vector $y_i(x)$ in both systems and their diameter is at most $L$, the gate-induced output difference is at most $L\operatorname{TV}(p,q)$. Indeed, the positive and negative parts of $q-p$ each have mass TV. Normalizing each gives two convex combinations of the same vectors, whose distance is at most $L$ by the triangle inequality. This argument also covers outputs in any normed vector space.

## How to calculate the exact spread

For each selected row $i$, $E_i$ contains the error vectors from quantizing its entire reference row to its assigned width or any higher supported width in 4, 8 and 16 bits. Include zero error for the exact reference. Row choices are independent. Use one shared activation with coordinates in $[l_r,u_r]$. The maximum attainable spread is

$$
D=\max_{i\ne j\in K}\max_{e\in E_i, f\in E_j}
\sum_r \max\{(e_r-f_r)l_r,(e_r-f_r)u_r\}.
$$

Each pair and each complete-row choice defines a linear functional whose maximum occurs at a box corner. The pair can be realized simultaneously because the rows are distinct. For one winner $D=0$. All box and weight values here lie on the $2^{-20}$ grid. The implementation uses exact integer numerators over $2^{40}$.

**Policy.** Require strict membership separation and $25D\le 1$. Since $\tanh(t)\le t$ for nonnegative $t$, this certifies TV at most 1%. Start with the minimum-payload membership plan. Keep excluded rows fixed and enumerate only promotions of selected rows. Choose minimum payload, breaking ties by lexicographic order of the width vector. Membership is preserved because each promoted menu is a subset of the original. If no candidate passes, withhold the quantized release and retain the approved reference. The comparator uses the smallest uniform width meeting the same conditions. These choices minimize cost within those policies. A global joint optimization could give different plans.

## Measurements

Run `python3 -B quality/gates.py` from the private-router project directory. [gates.json](gates.json) records every plan, exact spread numerator, numerical TV at the box center and numerical upper bound. We used the same 100 synthetic 8×32 top-three routers, seeds 31000–31099. Centers use the assigned packed widths. Bounds cover the entire box and every permitted whole-row upgrade.

| Policy | Median payload | Center TV above 1% | Certified by the 1% rule | Max center TV | Max TV bound |
|---|---:|---:|---:|---:|---:|
| Mixed, membership only | 176 B | 46 | 36 | 3.200% | 3.514% |
| Uniform, membership only | 256 B | 7 | 90 | 2.448% | 3.140% |
| Mixed, with guard | 192 B | 0 | 100 | 0.788% | 0.980% |
| Uniform, with guard | 256 B | 0 | 100 | 0.717% | 0.799% |

The mixed policy promoted rows in 64 cases, with a median increase of 16 bytes. At the guarded threshold it cost fewer bytes than uniform on 99 cases and tied once. All 100 admitted a quantized release. A failed certificate does not imply excessive drift at the center. Counts describe this generator only. Payload excludes metadata and packaging.

Checks cover 540 width plans on 20 tiny routers by independently enumerating all corners and whole-row options, six tight two-score examples and the eight scalar output corners for three experts. The theorem uses exact real arithmetic. Displayed softmax and hyperbolic tangent values use floating-point arithmetic. The exact integer guard avoids relying on those approximations for a release decision. No claim extends to changed expert outputs, changes in upstream activations between systems, non-renormalized routing, finite-precision inference kernels or downstream model quality.

## Does promotion leave bytes on the table?

Run `python3 -B quality/oracle.py` to reproduce [oracle.json](oracle.json). For each of the 27 possible width assignments to the three winners, check the spread guard. Once the winner widths pass, each excluded row needs only to satisfy its own comparisons with the fixed winners. Choosing that row's cheapest feasible width is exact because the guard depends only on winners and the payload cost adds across rows. If any excluded row has no feasible width, discard that assignment. Minimize over the remaining assignments. This search grows exponentially in the number of winners.

The joint oracle and full enumeration of all 6,561 assignments per case agreed on the cost and lexicographically first minimizing schedule in all 100 cases. **Joint optimization saved zero bytes over promotion in this cohort.** Both policies used a median of 192 bytes and 19,232 bytes in total. Guarded uniform used 32,384 bytes in total.

An additional constructed case shows why the tie need not hold in general. Set the first column to $(1/16,1/16,-1/16)$, the second to zero and the activation to $(1,0)$. The top two are selected. At 4 bits all three round to zero by the ties-to-even rule. The cheapest membership plan is $(4,4,8)$. With either winner still at 4 bits the allowed spread reaches $1/16$, above $1/25$. Promoting both winners yields $(8,8,8)$ at 6 bytes. The joint optimum can lower the excluded row to obtain $(8,8,4)$ at 5 bytes. The oracle checks this example separately from the 100-case cohort.

## Larger releases under the same gate rule

[large.py](large.py) revisits the previous eight synthetic 256 × 128 top-eight routers. [large.json](large.json) keeps the eight decisions. With a fixed precision plan for excluded rows, each eligible case searches at most 6,561 combinations of promotions on selected rows. A separate expected context binds the gate rule, version and synthetic case. The publisher requires both selection and drift protection before reissuing the records.

| Case | Center TV before | Center TV after | Upper bound after | Promoted rows | Weight bytes before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| 42000 | 2.359% | 0.403% | 0.904% | 5 | 26,240 → 26,560 |
| 42001 | 1.136% | 0.489% | 0.915% | 2 | 24,384 → 24,512 |
| 42002 | 1.246% | 0.228% | 0.611% | 3 | 25,024 → 25,216 |
| 42004 | 1.938% | 0.255% | 0.491% | 4 | 24,192 → 24,448 |
| 42007 | 1.339% | 0.444% | 0.806% | 3 | 24,384 → 24,576 |

The other three cases (42003, 42005, 42006) were withheld because the reference itself changes winners on their boxes. All five eligible revisions used a common 26,560-byte payload capacity. With the same header and both signatures each record grew from 29,929 to 30,249 bytes, an increase of 320 bytes or 1.07%. Each was decrypted, decoded and compared with the intended quantized rows. A local audit repeated the gate calculation. A recipient without the source must still trust the publisher. No held-out language-model workload was measured.

## Prior work

The drift inequality is established mathematics. See [Cohen and Fausti](https://arxiv.org/abs/2309.02413) for the Hilbert metric bound and [Wu and Xu](https://arxiv.org/abs/2606.07581) for the softmax form. [Mixtral of Experts](https://arxiv.org/abs/2401.04088) illustrates normalization over a selected set. [Routing-consistent quantization](https://arxiv.org/abs/2606.05688) studies related selection and score objectives. The question in this follow-up is how to certify whole-row precision choices over an activation box, including allowed rebuilds, and what the guarantee costs inside a signed record.

## Run from the private-router directory

Install the parent project's requirements for the signed-record experiment. The small gate and oracle tests use standard Python.

~~~sh
python3 -B quality/gates.py
python3 -B quality/oracle.py
python3 -B quality/large.py
python3 -B -m unittest -v test_followup
~~~

[Return to the project](../) · [Related signing experiment](../bundle/)
