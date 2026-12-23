# When Should a Quantum Link Recheck Access?

**[Second edition PDF](extension/Quantum-Authorization-v2.pdf)** · [New proofs, data and tests](extension/) · [Version 2 citation](../papers/cite/Quantum-Authorization-v2.bib)

One pause after 20 ms of silence cut modeled approval queries by 17.52% with at most 250 μs of added wait per request. Removing 13 long requests lowered the saving to 8.43%.

## First edition

Edgar Uribe · Working paper · 23 December 2026

[Paper](Quantum-Authorization.pdf) · [LaTeX and references](paper/main.tex) · [Data and transformations](PROVENANCE.md) · [Industry questions](../quantum-services/) · [Citation catalog](../papers/)

**A deadline for the last command start and a deadline for its outcome are different service commitments.** Even a fresh policy check at every command cannot force an admitted operation to return sooner. The paper derives a lower bound on how many possible policy-change times yield a late outcome, and an exact optimization under a budget of checks and a mandatory cap on dispatch age.

## What was measured

The [Pompili, Delle Donne et al. deposit](https://doi.org/10.4121/16912522.v1) includes timestamps for 10,500 requests and 402,553 command intervals. We retained long pauses. One interface command can encompass multiple underlying operations. The trace contains no policy changes, revocations or access checks. We simulated those decisions on the unchanged timeline. This is not an evaluation of a Cisco product or of Delft's security.

| Comparison at 20 ms | Checks | Late-outcome measure in seconds |
| --- | ---: | ---: |
| Once at the first dispatch of each request | 10,500 | 1,267.390 |
| Renew at dispatch when the last approval would be over 20 ms old | 48,458 | 567.692 |
| Optimal with 60,000 checks and a 20 ms dispatch limit, with hindsight | 60,000 | 453.693 |
| Fewest checks attaining the minimum, with hindsight | 61,458 | 453.259 |
| Check every command | 402,553 | 453.259 |

The measure is the length of the set of possible change times with a late outcome, summed over requests. It does not estimate incidence. Thirteen requests longer than ten seconds explain 58.9% of the measured-timeline floor. The 84.7% reduction in checks requires foresight. See [results](experiment.json), [separate dynamic program](independent.py) and [fixed-budget tests](test_budget.py).

A [periodic model](lead.json) accounts for the time a new decision needs to arrive. At an assumed 250 μs it covered every original start with 84,304 refresh attempts. At 500 μs it missed 74. Late decisions should hold or defer work under the stated policy. The replay counts conflicts without changing timestamps. A separate [local software experiment](verification_cost.json) measures valid signature verification on inert 128-byte records. Verification alone does not authorize a request.

## Reproduce

Run in this directory with Python 3.12 and Bash. The first command runs generated cases. The second downloads and verifies the original public archive. The third also checks the full trace, including the slower exact-budget replay.

~~~sh
bash verify.sh
python3 -B link_trace.py link.zip --download
bash verify.sh link.zip
~~~

No archive code executes. The [original source files](PROVENANCE.md) are attributed under CC BY 4.0. Local timing is optional and varies by host. We used cryptography 50.0.0 with the package's OpenSSL 4.0.1 backend.

~~~sh
python3 -B verification_cost.py
~~~

The [MIT license](LICENSE) covers the original code. Cite the paper separately. Build the PDF by running pdflatex twice on main.tex from the paper directory.
