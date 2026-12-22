# How many bits preserve the experts?

[Project index](../) · [Citation](CITATION.cff)

**Edgar Uribe** · 22 December 2026 · Working paper

[Read the 11-page paper](paper/Private-Routers.pdf) · [LaTeX source](paper/main.tex) · [Small cases](study.json) · [Larger cases](scale.json) · [Encrypted load results](deployment.json)

A mixture-of-experts model has a router that picks which experts to use. Rounding its weights can change those picks. This project asks how small a router file can be while keeping the same winners for an entire range of inputs, including when an authorized publisher later rebuilds some rows at higher precision.

We can solve that problem exactly with one minimum cut when the same experts must win. A single plan that has to satisfy arbitrary different winning sets can encode minimum vertex cover. That distinction matters when a model serves more than one type of request.

## Follow-up experiments

**[How much influence do the same experts retain?](quality/)** The membership-only plans moved more than 1% of the normalized vote at the test input in 46 of 100 synthetic cases. Requiring both membership and a 1% vote-shift bound cost a median 16 extra weight bytes. Reissuing five larger eligible encrypted records cost 320 more bytes each. These are local gate guarantees. No end-to-end answer accuracy was measured.

**[Sign each record or one index?](bundle/)** Under one release authority, a signed list of digests saved 50,045 bytes and 30 signature verification calls for a full 16-component load. A one-component cold read cost 550 more bytes. Each requested record still required its own key and authenticated decryption.

The working paper predates these follow-ups. Use the [quality scripts and data](quality/) and the [two signing runs](bundle/) for their methods, assumptions and prior art. Run the commands in those folders to repeat the new experiments. The main reproducer below covers the original paper.

## What ran

| Test | Result | Interpretation |
| --- | --- | --- |
| 100 synthetic 8 × 32 routers | 17,776 bytes across the row plans vs 31,104 under the best uniform widths | 42.85% fewer weight bytes in aggregate. A two-order greedy rule tied the cut on all 100. |
| 560 arrangements of a constructed close decision | Greedy needed 176 bytes vs 160 in 56 arrangements | Exact optimization can matter. These arrangements describe one deliberately constructed problem. |
| Eight synthetic 256 × 128 routers | Five qualified. The original scores failed the requested guarantee on three | The loader experiment packaged only the five eligible routers. |
| Five signed, encrypted releases | 29,929 bytes each, including 3,373 signature bytes | All five decoded correctly and chose the expected eight experts at the center. The calculated common uniform alternative uses 68,970 bytes with one width byte. |
| 405 distributions at each of nine privacy budgets | The predicted length-only minima were attained simultaneously | A finite check of the one-release formula. The paper also treats repeated independent releases. |

**The guarantee covers a bias-free linear router on a declared activation box under exact arithmetic.** It covers expert membership. It gives no guarantee about gate scores, language-model quality, floating-point execution, out-of-box inputs or throughput. Everything measured here uses synthetic weights. There are no trained checkpoints or credentials.

## Run locally

Python 3.12.16 and the pinned cryptography package were used. The optimization scripts use the Python standard library. For the encrypted record experiments use a fresh virtual environment and a platform with ML-DSA support. Run from this folder.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B -m unittest discover -v
python -B reproduce.py
~~~

The reproducer runs the small sweep, all eight larger cases, the order controls, length calculations and the signed record demos. Allow several minutes for the larger tests. Fresh keys, signatures and ciphertexts stay in memory. Only deterministic summaries are compared. After dependencies are installed the experiments need no network or hosted runners.

## What the files do

- [router.py](router.py) implements integer arithmetic, bit packing, the minimum cut and a [stronger coordinate interval baseline](HULL.md).
- [study.py](study.py) computes exact margins over whole rows at every permitted precision. Each allowed row is rebuilt from the master, never widened from an already rounded artifact. The fixed-only baseline checks a single release. See [study.json](study.json).
- [controls.py](controls.py) checks the order example and a simple per-row lower bound. The latter solves 85 of 100 small cases and all five feasible larger cases. See [controls.json](controls.json).
- [padding.py](padding.py) enumerates length distributions without using a cipher. See [padding.json](padding.json).
- [package_demo.py](package_demo.py) implements the small local reference audit and the worker decoder. [package-results.json](package-results.json) records three accepted packages and 21 expected rejections.
- [scale.py](scale.py) and [deployment.py](deployment.py) generate the larger plans and load eligible releases. No release is made for cases where the original router already violates the desired membership.
- [The test suite](test_menu.py) includes an independent fractional calculation of the whole-row margins. The [interval tests](test_router.py) cover bit packing, cut states and monotonicity. The [graph checks](test_graph.py) cover all 64 labelled four-vertex graphs.

## Security and use

The local prototype protects packed weights and width choices with AES-256-GCM. The receiver requires both Ed25519 and ML-DSA-65 signatures. The symmetric key, trusted verification keys, expected context and reference-policy digest are provided separately inside the experiment. There is no network key exchange. A trusted worker sees the decrypted rows and relies on the publisher for the numerical claim. A separate auditor holding the original rows can repeat the calculation.

This code is an experiment. It provides no protection from the machine authorized to decrypt, no remote attestation, no revocation or rollback service, no safety guarantee for untrusted inputs, and no production key management. Constant record length covers only that observable for a fixed family. Runtime, identity, memory traces and network traffic remain outside the claim.

## Where this comes from

[What survives rounding](https://github.com/edgaruribe369/rounded-away) · [Why expert choices flip](https://github.com/edgaruribe369/weight-lab/blob/80880297a23ac0ba36b73c5206d68ebc61e06800/papers/close-calls.pdf) · [Where the next bit should go](https://github.com/edgaruribe369/weight-lab/blob/80880297a23ac0ba36b73c5206d68ebc61e06800/papers/next-bit.pdf)

The paper discusses prior research on routing consistency, certified quantization, graph cuts and padding. This is a self-published working paper without a priority or peer-review claim. Original software and accompanying software documentation are under the [MIT license](LICENSE). The manuscript and its source in `paper/` remain separate, copyright 2026 Edgar Uribe.
