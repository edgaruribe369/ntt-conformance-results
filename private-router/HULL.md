# Baseline with independent coordinate intervals

Edgar Uribe

This appendix uses a stronger uncertainty set than the whole-row analysis in [the paper](paper/Private-Routers.pdf). All examples use synthetic data.

## What can be certified

An authorized publisher holds a fixed linear router with scores $Wh$. Can it choose the minimum number of payload bytes such that every allowed weight and every activation in a declared box retain the same set of top $k$ indices? This question concerns membership. Rankings inside the set, expert outputs and downstream tokens may still change.

For $b$ in $\{4,8,16\}$, let $Q_b$ round to the nearest signed fixed-point value of step $2^{1-b}$ with ties to even. Reject overflow. For an authorized scalar weight $w$ define

$$I_b(w) = \operatorname{hull}\big(\{w\}\cup\{Q_d(w):d\ge b,\ d\in\{4,8,16\}\}\big).$$

The hull is the smallest closed interval containing those values. Larger widths only shrink the interval. This property follows from set inclusion even when nearest-rounding cells fail to nest. Independent coordinate intervals permit more variations than deterministic quantization. The price of that stronger requirement is measured below.

For selected $i$ and excluded $j$, let $[A_r,B_r]=I_b(W_{ir})-I_c(W_{jr})$ and $h_r\in[x_r,y_r]$. The exact worst-case pair margin for this product of intervals is

$$M_{ij}(b,c)=\sum_r\min\{A_rx_r,A_ry_r,B_rx_r,B_ry_r\}.$$

A bilinear function on a rectangle attains a minimum at a corner. Each coordinate may attain its own minimum independently. Subtracting the weight intervals first preserves the shared activation. Requiring every margin strictly positive gives exactly the robust membership condition. Ties fail. The demonstration inputs use multiples of $2^{-20}$, so all comparisons use integer numerators over $2^{40}$. Actual floating-point kernels require their own error bounds.

## Why a single cut works for a fixed selected set

A failing pair at widths $b,c$ rules out every pair of widths at most $b,c$ respectively. Thus row $i$ must exceed $b$ or row $j$ must exceed $c$. Use a threshold node per row at 4 and 8 bits. On selected rows a paid upgrade places the node on the sink side. On excluded rows a paid upgrade places it on the source side. Charge the extra row bytes on the corresponding source or sink edge. Add an edge prohibiting a paid second upgrade without the first. Each failed pair adds an edge from the selected threshold to the excluded threshold, with a forbidden capacity larger than the cost of every upgrade combined. For an impossible upgrade beyond 16, use the source for a selected row or the sink for an excluded row.

A cut avoiding these prohibitions encodes exactly a feasible schedule and charges precisely its extra bytes above 4 bits per entry. Every feasible schedule induces such a cut. The construction uses the fixed division into selected and excluded rows.

## Why the fixed division matters

A single shared precision schedule across boxes with changing winners can encode **minimum vertex cover**, even with one weight matrix and $k=1$. Given a graph, use one row per vertex and one column per edge. Pad to an even width $d$. For edge $e=(i,j)$ orient the endpoints arbitrarily. Put $+1/32$ in row $i$, $-1/32$ in row $j$ and $-1/4$ elsewhere in column $e$. Require $i$ to win on the singleton activation box containing the unit vector for $e$.

At 4 bits both endpoint intervals contain zero, allowing a tie. Upgrading either endpoint to 8 bits enforces strict separation. All other rows remain below either endpoint. Every 8-bit value in this construction is already exact. Therefore the upgraded rows cover all edges if and only if all boxes pass, and an optimal schedule needs only 4 and 8 bits. With $n$ rows and minimum vertex cover size $\tau$, the optimal payload is $(n+\tau)d/2$ bytes. This limitation concerns unrestricted changes of winner across boxes. A single fixed top-$k$ set still has the exact cut construction above.

## Reproducible scope

Run `python3 -B router.py` and `python3 -B -m unittest -v test_router test_graph` from this directory. All counts below exclude metadata and encryption.

| Synthetic 8×32 case | Required top three | Uniform bytes | Two-order greedy bytes | Cut bytes | Weaker fixed-only bytes |
|---|---|---:|---:|---:|---:|
| 0 | 0, 1, 2 | 512 | 256 | 256 | 176 |
| 1 | 2, 4, 7 | 256 | 192 | 192 | 128 |
| 2 | 1, 3, 6 | 512 | 320 | 320 | 144 |

The fixed-only column checks just the deployed rounded values over the same activation box. Greedy starts at each feasible uniform width and tries reducing each row in forward and reverse order. It ties the optimum on all three examples. A separate constructed case in `test_router.py` costs 176 bytes by greedy and 160 by cut. Enumeration of all $3^8$ schedules for each example confirms every cut optimum. The three examples admit one common schedule of 352 bytes, established by enumeration.

The tests also check 800 monotone two-edge instances, 128 two-dimensional margin calculations against explicit corners, packing against exact rational rounding and all 64 labelled four-vertex graphs under 81 schedules each. These checks do not measure deployment accuracy or real model storage savings.

A publisher could bind an authorized artifact digest, arithmetic specification, activation scope identifier and pass result in a signed manifest. Keep weights, per-row schedules, intervals and individual margins inside the approved environment. Readers then rely on the publisher for the computation. A signature alone supplies no independent numerical verification or confidentiality. An end-to-end deployment needs evidence that upstream activations satisfy the stated box.

## Connection to earlier drafts

- [Rounded Away, Not Gone, Lemma 1, pp. 2–3](https://github.com/edgaruribe369/rounded-away/blob/b3e04eb43e07a0e1df87012c44210270a7d736d3/paper/rounded-away.pdf) describes inverse rounding intervals. The forward hull here starts with the authorized original.
- [Close Calls](https://github.com/edgaruribe369/weight-lab/blob/80880297a23ac0ba36b73c5206d68ebc61e06800/papers/close-calls.pdf) motivates testing expert membership. Its generalization target was missed.
- [Where the Next Bit Should Go](https://github.com/edgaruribe369/weight-lab/blob/80880297a23ac0ba36b73c5206d68ebc61e06800/papers/next-bit.pdf) motivates comparing actual bytes. That study used one model.
- [Fair Merge, Theorem 1](https://github.com/edgaruribe369/fair-merge/blob/835d75bd8317c79a03b3ddb26308a9a266856186/docs/PROOF.md) optimizes a column-wise noise objective. A router decision requires a separate margin condition.

These are author drafts. No claim of research priority or peer review is made.
