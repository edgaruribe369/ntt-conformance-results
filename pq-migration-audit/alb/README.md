# Import AWS Application Load Balancer logs offline

Edgar Uribe · MIT · Python 3.10 or later, standard library only

This prototype estimates which key exchange an Application Load Balancer (ALB) reported for each logged incoming TLS request. It reads local files only. It measures one hop, named `edge`. A proxy in front of the ALB or a backend behind it needs its own evidence.

**The population is the supplied access records.** AWS documents best-effort access logging and delayed delivery. A missing connection record makes a logged request unknown. A missing access record leaves the request entirely outside these counts. Before making a fleet claim, reconcile the population with a separate request accounting system. Check that it covers the same listeners, time window, error responses and retries.

## Synthetic example

Run these commands from this directory using fresh directory names. No AWS account, SDK, credentials or external targets are involved.

~~~sh
python3 -B test_alb.py -v
python3 -B test_alb.py --demo demo
python3 -B alb_import.py --access demo/access.log --connections demo/connections.log.gz --out imported
~~~

The example includes five invented access records. Four enter the roster. A secure WebSocket is counted separately because its log covers a connection. Two HTTP/2 requests share a hybrid label, one HTTPS request has a classical label and a session reuse marker, and one gRPC request has no matching connection. The CLI writes three UTF-8 files and prints the JSON summary.

| File | Contents |
| --- | --- |
| `roster.csv` | One dense `request_id` per in-scope access row, starting at `r000000001` |
| `observations.csv` | `request_id,hop,group,source` with a reported label or an empty group and source `unknown` |
| `summary.json` | Counts of inputs, requests, exclusions, session reuse, missing fields and unknown reasons |

Feed the two CSVs to the audit with only `edge` required. At a 93% target, the default audit leaves all four requests unresolved, giving an interval of 0–4. If one accepts reported labels for a separate descriptive analysis, the interval is 2–3 of 4 and falls below the target. These results were checked against the audit library on synthetic logs only. Live AWS output has yet to be validated.

**A reported group alone cannot establish a fresh hybrid exchange.** The adapter never promotes a label to `current`. Session reuse can make a label ambiguous if it refers to an earlier handshake. Access field 20 marks session reuse, and the count is per request. The adapter preserves a reported group on these rows and makes no inference about freshness or authentication. Absence of the reuse marker alone proves neither. Keep the default trust policy until provenance is independently checked.

## Input contract

Use trusted local UTF-8 plain or gzip files in the AWS space-delimited legacy format. The gzip filename must end in `.gz`. Supply one or more files after each flag. Include connection history from before the access window for long-lived connections. Supply one load balancer and one coherent cohort. The importer does no timestamp filtering. Avoid CloudWatch JSON exports, transformed records and CSV exports.

- The [AWS access fields](https://docs.aws.amazon.com/elasticloadbalancing/latest/application/load-balancer-access-logs.html) define type 1, load balancer 3, cipher and protocol 15–16, session marker 20 and connection ID 30. Field 18 is a request header and is never a join key.
- The [AWS connection fields](https://docs.aws.amazon.com/elasticloadbalancing/latest/application/load-balancer-connection-logs.html) define protocol and cipher 5–6, success 11, connection ID 12, key exchange 13 and load balancer 14. The importer matches IDs exactly. When field 14 is unavailable, the caller must establish common provenance.
- Each `https`, `h2` and `grpcs` row counts once, including error responses. Access records can share a connection. Exclusions `http`, `ws` and `wss` are counted by type. Unknown types stop the import. Verify that requests equal reported plus unknown, and that adding the exclusions gives the input access count.
- Missing IDs, unsuccessful or unmatched connections, missing TLS metadata, protocol or cipher disagreements, absent key exchanges and unusable labels yield unknown. The parser accepts decimal codes 0–65535 or ASCII names up to 64 characters starting with a letter and containing a digit, with letters, digits, underscores and hyphens only. It excludes labels starting with `TID_`. Recognition of a group for policy purposes happens separately in the audit.
- The parser requires access fields through 29 and connection fields through 12, with standard quoting. It ignores appended fields after 30 and 14 respectively. Blank lines, malformed prefixes, lines over 1 MiB, repeated input files, mixed load balancers, repeated nonempty connection IDs or zero in-scope requests stop the import. A nonzero exit invalidates the run. Use only a new destination in a private working directory.
- Access records stream in file and line order. The connection index must fit in memory. Distinct copies of the same access rows will inflate counts. Deduplicate input deliveries upstream. Matching by IP, timestamp, or row position is never attempted.

## Data handling

**Never join separate imports on the generated IDs.** Each run restarts the counter. Neither ID equality nor record order links an edge observation to an origin request. Multi-hop analysis requires a different export with verified common request identifiers.

Output excludes source addresses, request lines, user agents, ARNs, certificates, timestamps and trace IDs. Counts, order and permitted group labels remain visible. Treat outputs as sensitive operational metadata. The label check is a syntax filter and cannot guarantee anonymity for arbitrary, modified or untrusted input. Keep raw logs, examples containing real events and generated output outside source control.
