# A perfect migration score with fewer successful requests

Edgar Uribe · Live local HTTPS study · 22 December 2026

A policy change raised hybrid coverage among successful requests by 20 percentage points. It added zero hybrid completions. The change excluded every classical-only request in this designed example.

| Listener policy | Completed / planned | Hybrid / completed | Hybrid / planned | Incompatible |
| --- | ---: | ---: | ---: | ---: |
| Hybrid and classical | 100 / 100 | 80 / 100 | 80 / 100 | 0 |
| Hybrid required | 80 / 100 | 80 / 80 | 80 / 100 | 20 |

**Operational decision.** Before requiring hybrid key exchange, compare the same planned cohort under both policies. Report how many requests completed, how many met the policy and how many never reached HTTP. If a team requires hybrid exchange and successful service for every job, both configurations fall short for different reasons. An intentionally rejected request can be a correct policy outcome while still reducing availability. Track approved exclusions separately and keep the original denominator visible.

## Reproduce

Run locally with Node.js 24.24.0, OpenSSL 3.5.10 and Python 3.12.16 as tested. No external modules or network targets are needed. Use plain Node without diagnostic or session-key logging options.

~~~sh
python3 -B audit.py
node matrix.js > fresh.json
python3 -B audit.py fresh.json
~~~

[Recorded counts](observed.json) and [derived percentages](results.json) describe one run. Two further runs produced the same aggregate counts. The offline audit checks the declared client mix, group compatibility, server acceptance and application receipts. Five deliberately inconsistent copies must fail.

## Controls and limitations

One process creates two loopback HTTPS listeners sharing a temporary in-memory ECDSA certificate for localhost. Each of 100 logical jobs contacts both listeners, alternating order. There is one fresh TLS 1.3 connection attempt per request. Every fifth job offers only X25519. The other 80 offer X25519MLKEM768 and X25519. Successful requests require trusted certificate and hostname verification, the negotiated group from the client socket and a unique response receipt. The script reconciles failed handshakes with the server's no-common-group count. It rejects other errors. Error strings are specific to the recorded runtime.

The 80/20 mix is deliberate. It tests a reporting choice on local configurations. It estimates neither field incidence nor performance and identifies no vulnerability. Counts refer to job attempts, not distinct physical customers. Real traffic may retry or share connections. Independently count scheduled work and reconcile it with available TLS and HTTP records.

[Deployment context](https://docs.aws.amazon.com/elasticloadbalancing/latest/application/describe-ssl-policies.html) and [connection log semantics](https://docs.aws.amazon.com/elasticloadbalancing/latest/application/load-balancer-connection-logs.html) illustrate the importance of compatibility and failed handshakes. No external provider was tested. The parent MIT license covers the original test code.
