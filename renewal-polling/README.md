# When Renewal Targets Are Redrawn

**Edgar Uribe · Working paper · 23 December 2026**

[PDF](Renewal-Polling.pdf) · [LaTeX and bibliography](paper/main.tex) · [BibTeX](../papers/cite/Renewal-Polling.bib) · [RIS](../papers/cite/Renewal-Polling.ris)

A certificate authority can leave its suggested renewal window unchanged while successive decisions by a client change the distribution of work. If every client starts with one random target and keeps it, checks six hours apart over 72 hours put 50% of first decisions by the midpoint. Drawing from scratch at each check puts 88.86% there. This comparison uses a past-only test, independent continuous draws, a check at the start and no other reason to renew.

The early bias was [discussed in 2023](https://community.letsencrypt.org/t/thoughts-from-starting-to-play-with-ari/200276?page=3). This study asks how small the busiest expected batch can be, what that does to load per interval, and how a shared reset changes the answer. It treats the stable-window case separately from [moving a renewal window](../renewal-recourse/).

## Main results

For 24 decisions and gaps of at most one twelfth of a window, the model gives the following minimum peaks. Each row optimizes its own grid. The quantity is the largest expected fraction of a synchronized cohort deciding at one visit.

| Timing rule | Best peak |
|---|---:|
| Retain one draw | 4.17% |
| Redraw independently at every check | 5.56% |
| Retain, allowing an unknown reset with probability at most 25% at each visit | 8.52% |
| Retain, allowing one shared reset at any one visit | 25.53% |

In the last case allowing multiple resets cannot increase this worst value. The reset calendar must be independent of the selected times. Expected loads do not give tail guarantees for realized batches. Sections 4–12 derive the results, including the relation to earlier work on chain sequences. Section 14 adds minimum and maximum gaps on an integer clock.

## Try a constrained calendar

Run in this directory with Python 3.12 and the standard library.

~~~python
from fractions import Fraction
from finite import solve
peak, ratio, visits, hours = solve(72, 12, 5, 7, Fraction(5, 2))
print(float(peak), float(ratio), float(visits), hours)
~~~

The example uses 12 intervals of five to seven hours and limits the ratio of mass to normalized width to 2.5. The best peak is about 18.46%. With a ratio limit of two, the solver returns None for these settings. This is a planning comparison. Real clients must account for issuer instructions, error backoff, emergency policies, expiry and replacement. Read [RFC 9773](https://www.rfc-editor.org/rfc/rfc9773.html) for the protocol.

## What the software replay establishes

- [Certbot](certbot/) runs five selected upstream routine bodies with a simulated clock, storage, network and certificate dates.
- [Boulder](issuer/issuer.py) runs the ordinary renewal window and retry functions in a temporary Go program. Controlled inputs hit all 8,640 integer header bins. [issuer.json](issuer/issuer.json) records the eight window fixtures and digests.
- [The aligned comparison](cross/) uses the Certbot functions and a model of the Boulder rules. Its six-hour cadence begins with a poll at window start. The client may take a different path when a fetch is suppressed.
- [The phase calculation](phases.py) integrates over the time to the first visit and assumes a stationary distribution of prior retry states. [A second implementation](check_phases.py) enumerates calendars independently. [Results](phases.json) give exact rational values under these assumptions.

The code never contacts an issuer. The implementation versions are real and the schedules are constructed. A first positive decision after a suggested window does not establish expiration, failed issuance or service disruption.

## Reproduction

Run from this folder with assertions enabled. Tested with Bash, Python 3.12.16 and Go 1.27.5. The following steps use the checked-in fixtures and the Python standard library only.

~~~sh
set -eo pipefail
python3 -B test_minimax.py | cmp - minimax.json
python3 -B check_reset.py | cmp - check_reset.json
python3 -B fractional.py | cmp - fractional.json
python3 -B finite.py | cmp - finite.json
python3 -B figure.py | cmp - paper/figure.tex
python3 -B phases.py | cmp - phases.json
python3 -B check_phases.py | cmp - check_phases.json
~~~

To replay the upstream routines, set CERTBOT and BOULDER to the root directories of unmodified checkouts of [Certbot v5.12.1](https://github.com/certbot/certbot/tree/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c) and [Boulder v0.20261214.0](https://github.com/letsencrypt/boulder/tree/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57). Only the two files listed in the [Certbot instructions](certbot/) and two Boulder files, [core/objects.go](https://github.com/letsencrypt/boulder/blob/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57/core/objects.go) and [wfe2/wfe.go](https://github.com/letsencrypt/boulder/blob/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57/wfe2/wfe.go), are required. The programs verify the full file digests before compiling selected functions. No certificate or key is required. The Go harness needs a writable working directory and build cache.

~~~sh
set -eo pipefail
python3 -B issuer/issuer.py "$BOULDER" | cmp - issuer/issuer.json
python3 -B certbot/replay.py "$CERTBOT" | cmp - certbot/replay.json
python3 -B cross/cross.py "$CERTBOT" | cmp - cross/cross.json
~~~

Rebuild the PDF with two passes of pdflatex on main.tex in the paper folder. The [MIT license](LICENSE) covers original code only. Upstream source stays outside this project under its own terms. The manuscript and its references retain separate terms.
