# Independent HTTP representation replay

The fixture exchanges HTTP/1.1 request fields and serialized response messages in memory. Python's standard HTTP parser reads each response. The origin sends one byte interval and a strong ETag for a fixed identity-coded representation. The runner tests every modeled window order from the previous root-window paper. It confirms that the reassembled byte string equals the corresponding pinned signed file before advancing its simulated root index. It does not implement a TUF verifier, a deployed origin, on-disk durability, redirects, general HTTP framing or timed traffic. Starting with already verified archival files isolates the effect of resuming transfers. For the original offline signature and source verification, see the previous paper's [provenance and checks](https://github.com/edgaruribe369/ntt-conformance-results/blob/93aba59df023e17396174e502c34a6088e920c67/root-windows/PROVENANCE.md).

## Reproduction

Use Python 3.12 or later. Save numbered files 2 through 16 from each commit-pinned public archive into separate local folders. Use raw file bytes without JSON reformatting.

- [Sigstore classical production root history, 188cafab](https://github.com/sigstore/root-signing/tree/188cafab2cae44fa488fe016155a040cf5132344/metadata/root_history).
- [Sigstore classical staging root history, 92015845](https://github.com/sigstore/root-signing-staging/tree/920158456f6ed02618a53c30ee3a5f54172517fc/metadata/root_history).

```sh
python3 -B http_replay.py --production /path/to/production/root_history --staging /path/to/staging/root_history
```

| Archive | Retention cap in bytes | Orders finishing |
|---|---:|---:|
| Production | 0 | 29/70 |
| Production | 1,020 | 61/70 |
| Production | 1,021 | 70/70 |
| Staging | 0 | 48/252 |
| Staging | 921 | 231/252 |
| Staging | 922 | 252/252 |

The runner also checks 200 replacement and range-ignored responses, a 416 response, bounded whole-object size, missing total size, weak tags, range offsets and content coding. Server error bodies are empty in these fixtures. The budget represents downloaded representation payload only. Real contacts need separate provision for error response bodies, protocol headers, retries and verification time. The prefix cap excludes temporary in-window assembly and metadata bookkeeping. Actual client support is a separate implementation task. The calendar examples assume a stable identity representation and a cooperative server that returns each requested supported range within the supplied window.

## Interoperability boundary

Use a single contiguous prefix keyed by repository, exact versioned resource, effective origin and selected representation. An ETag is a representation validator. Continue to use TUF's ordinary full verification of the completed file against adjacent version and both root roles before durable installation. Keep cached partial bytes untrusted and separate from the trusted metadata store. A TUF freshness decision remains with the normal updater.

RFC 9110 §13.1.5 permits a Range request conditioned on a strong validator using If-Range. It prohibits using a weak entity tag in If-Range. The fixture also requires a matching strong ETag on each 206 response. It handles a 200 as a new representation beginning at offset zero. A 416 clears the local partial so a later request can begin at zero. A conforming origin can ignore a range or return a partial response for less data than requested. Reserve a discard-and-retry mode in planning when supported ranges and stable validators cannot be assumed. Fixing identity coding avoids mixing offsets in different encodings. A deployment should handle cache-control and selected variants explicitly.

## Primary and prior work

- Fielding, Nottingham and Reschke. [RFC 9110, HTTP Semantics](https://www.rfc-editor.org/rfc/rfc9110.html), June 2022, §§8.8.3, 13.1.5, 14 and 15.3.7.3. These sections establish validators, conditional range responses and rules for combining ranges.
- Fielding, Nottingham and Reschke. [RFC 9111, HTTP Caching](https://www.rfc-editor.org/rfc/rfc9111.html), June 2022, §§3.3–3.4. These sections explicitly permit completing an incomplete cached representation with a range sharing its strong validator.
- [TUF Specification 1.0.34, §5.3](https://theupdateframework.github.io/specification/v1.0.34/#update-root), 22 January 2026. It specifies adjacent root verification, threshold checks and persistence of complete roots.
- [python-tuf v4.0.0 fetcher interface](https://github.com/theupdateframework/python-tuf/blob/v4.0.0/tuf/ngclient/fetcher.py#L74-L120), [stock requests fetcher](https://github.com/theupdateframework/python-tuf/blob/v4.0.0/tuf/ngclient/_internal/requests_fetcher.py#L71-L117), and [root loop](https://github.com/theupdateframework/python-tuf/blob/v4.0.0/tuf/ngclient/updater.py#L307-L332). The stock path makes an ordinary streaming GET and sends a complete bounded byte string to the updater. A custom fetcher is an integration point. Deliver the complete representation and apply the configured bound to its full size.
- [python-tuf #2605, Caching TUF metadata](https://github.com/theupdateframework/python-tuf/issues/2605), 12 April 2024. The draft discusses caching versioned metadata and conditional timestamp refreshes. The exact window-dependent retention budget here is a different question.
- Alon, Azar and Berlin. [The Price of Bounded Preemption](https://www.cs.tau.ac.il/~nogaa/PDFS/preemption1.pdf), ACM Symposium on Parallelism in Algorithms and Architectures, 2018, DOI 10.1145/3210377.3210407. They bound the number of preemptions when choosing or scheduling jobs. The present fixed-order model caps the bytes retained from a single next object across interrupted windows.
