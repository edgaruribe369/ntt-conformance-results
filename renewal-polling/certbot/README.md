# Offline replay of Certbot renewal decisions

Edgar Uribe · 23 December 2026

[replay.py](replay.py) runs five selected routine bodies from [Certbot v5.12.1](https://github.com/certbot/certbot/releases/tag/v5.12.1) using controlled inputs. [replay.json](replay.json) records the first positive decision at each visit. Neither a running client nor a certificate authority is required.

## Reproduce

Use an existing source checkout of [certbot/certbot at 0e514e5](https://github.com/certbot/certbot/tree/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c) or place the two source files below at the same relative paths under one directory. Run from this folder with Python 3.12 and Bash.

~~~sh
set -eo pipefail
python3 -B replay.py /path/to/certbot-source | cmp - replay.json
~~~

The program checks each complete file against its SHA-256 digest before compiling selected syntax trees. It requires byte-identical inputs, including line endings. No upstream source is bundled.

| File | SHA-256 |
|---|---|
| [acme/src/acme/client.py](https://github.com/certbot/certbot/blob/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c/acme/src/acme/client.py#L307-L376) | `13177bdea1e3addfa133a61d44dec775a7c158c4bda918fbc8992372d26f8c7c` |
| [certbot/src/certbot/_internal/renewal.py](https://github.com/certbot/certbot/blob/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c/certbot/src/certbot/_internal/renewal.py#L365-L491) | `71acfb11c06285656ede38a37e7c8b2dc719eb7507cad15dc202e29e7b6a54c0` |

The harness selects `ClientV2.renewal_time`, [`ClientV2.retry_after`](https://github.com/certbot/certbot/blob/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c/acme/src/acme/client.py#L538-L568), `_ari_renewal_time`, `_default_renewal_time` and `should_autorenew`. These bodies execute without edits. The test replaces the clock, uniform draws, storage, lineage, certificate parser, logging, HTTP and decoded response with local fixtures. Imports, installation, request handling, retry failures, certificate issuance and subsequent scheduling delays are outside its scope. The harness assumes a new invocation reads back exactly the persisted configuration. The upstream project also tests [response handling](https://github.com/certbot/certbot/blob/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c/acme/src/acme/_internal/tests/client_test.py#L501-L549) and [retry persistence and suppression](https://github.com/certbot/certbot/blob/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c/certbot/src/certbot/_internal/tests/renewal_test.py#L474-L546).

## What the experiment measures

The unchanged suggested window starts at midnight UTC on 1 January 2026 and lasts 72 hours. Visits occur every six hours from hour 0 through hour 72. Each successful response carries an integer Retry-After value. Automatic renewal is enabled, the mock certificate is valid for 90 days, revocation is false, and no custom renewal interval is set. In the first two scenarios the ordinary two-thirds-of-lifetime threshold is 960 hours after window start. In the third it is nine hours after window start.

| Retry-After | Default threshold | Mean hour of first positive decision |
|---:|---:|---:|
| 6 h | 960 h | 24.21644 |
| 12 h | 960 h | 33.29630 |
| 12 h | 9 h | 17.00000 |

On an eligible visit the routine draws a new target and tests whether the current time is strictly later. The only ARI configuration entry written in these cases is the next permitted check time. When Retry-After suppresses an ARI fetch, the lifetime fallback can produce a positive decision. In the third scenario one sixth decide at hour 12 and five sixths at hour 18. The latter decisions occur without another ARI draw.

Each reachable visit evaluates all twelve six-hour midpoints, including duplicate branches where no draw occurs. Every branch must produce the same written state before the harness can pool survivors. A branch receives one twelfth of the probability remaining from prior visits. This is exact for ideal independent continuous draws at these thresholds because each threshold is a bin boundary. Floating-point draws in a deployed process need not match that idealization exactly. Thirteen separate equality checks include the window endpoints. The 360 branch evaluations and 13 tie checks are deterministic tests. They provide no sample of actual customer timing.

Original test code is MIT licensed. Certbot remains under the [upstream Apache 2.0 license](https://github.com/certbot/certbot/blob/0e514e5a839af00c4cf54b0e9bb49a72f6ba339c/LICENSE.txt).
