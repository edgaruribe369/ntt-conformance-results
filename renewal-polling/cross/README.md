# A six-hour calendar with variable Retry-After

Edgar Uribe · 23 December 2026

[The calculation](cross.py) feeds a timing model based on published Boulder source into five extracted Certbot routines. The [results](cross.json) give exact fractions for modeled outcomes on a particular grid. The program does not execute Boulder, install Certbot, contact an issuer or observe a production fleet.

## Reproduction

Place both Certbot source files as described in the [offline replay](../certbot/). Use Bash and Python 3.12 from this folder. The only local dependency is [replay.py](../certbot/replay.py), which checks source hashes before selecting the routines.

~~~sh
set -eo pipefail
python3 -B cross.py /path/to/certbot-source | cmp - cross.json
~~~

## Timing model

The issuer model follows [Boulder at 68d322b](https://github.com/letsencrypt/boulder/tree/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57).

- [Ordinary window selection](https://github.com/letsencrypt/boulder/blob/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57/wfe2/wfe.go#L2310-L2352) uses the stored issuance and expiration timestamps. Incident and revocation handling is outside this experiment.
- [Window calculation](https://github.com/letsencrypt/boulder/blob/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57/core/objects.go#L454-L473) takes the elapsed time from issuance to expiration plus one second. The center lies one third of this duration before expiration, or one half for lifetimes shorter than ten days. The half-width is one percent. All four examples have integral second boundaries.
- [Retry-After generation](https://github.com/letsencrypt/boulder/blob/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57/wfe2/wfe.go#L2940-L2959) perturbs six hours by up to twenty percent in either direction and truncates to whole seconds. Idealizing the random input as continuous uniform gives equal weight to each integer from 17,280 to 25,919 inclusive. Each response draws independently of prior waits and renewal targets.

The fixtures equate issuance and NotBefore at midnight UTC on 1 January 2026. Expiration and NotAfter equal that date plus the indicated lifetime minus one second. Alignment is an assumption. Boulder [records the current clock](https://github.com/letsencrypt/boulder/blob/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57/ca/ca.go#L451-L456) and [stores expiration from the certificate](https://github.com/letsencrypt/boulder/blob/68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57/sa/sa.go#L333-L340). A backdated NotBefore can change the result. The client computes its own threshold from NotBefore to NotAfter without the issuer's extra second.

The first visit is a successful poll at the start of the suggested window. Every subsequent visit is exactly six hours after the last. No prior cached deadline, local configuration override, revocation or network failure affects these visits. The mock clock does not advance within a visit. The response is always successful when a request is due. A suppressed request can trigger a positive decision through the lifetime fallback.

## Exact integration

On the 90-day fixture the program tries all 8,640 integer Retry-After headers. For each it records initial state at hour zero, then separately checks the same state six and twelve hours later. The 25,920 calls split headers into 4,321 values allowing a new request at hour six and 4,319 suppressing that visit. All allow a new request by hour twelve. Since the routine only compares the saved timestamp with the current clock, headers in one class have the same effect at later visits on this grid. The integration uses 21,600 and 21,601 seconds as representatives.

All visit times strictly inside the window divide it into bins. The first-positive test on a permitted visit is constant for targets strictly inside each bin. The code tries each midpoint, weighted by bin width, on each reachable state for each representative header. It pools the remaining probability by saved retry time. This requires 586 additional routine evaluations across the four fixtures. The calculation is exact for the ideal independent continuous draws assumed here. It does not reproduce the finite random generators' rounding behavior.

| Assumed lifetime | Width in hours | Mean first positive hour | Probability via lifetime fallback |
|---:|---:|---:|---:|
| 160 hours | 3.20 | 6.0000 | 0.49988 |
| 45 days | 21.60 | 13.1325 | 0.34435 |
| 64 days | 30.72 | 16.3293 | 0.30895 |
| 90 days | 43.20 | 20.4137 | 0.24077 |

Every hour is measured from window start. First positive means the routine would request autorenewal. In the shortest fixture the next visit comes after the suggested window, regardless of which decision path it takes. A suggested window is distinct from a validity deadline. These scenarios cannot establish a missed validity deadline or the share of clients that experience any given delay.

The original harness is MIT licensed. Certbot and Boulder retain their respective upstream licenses.
