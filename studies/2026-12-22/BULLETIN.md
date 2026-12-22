# A correct TLS migration total can hide wrong connection labels

**Edgar Uribe** · Engineering bulletin · 22 December 2026

In a controlled TLS 1.3 study, 128 of 256 resumed connections used hybrid key exchange. Copying the group from each initial connection to its resumption would have produced **exactly the same 50% total while mislabeling 128 connections**.

The errors canceled. In each run, 64 connections changed from classical X25519 to hybrid X25519MLKEM768. Another 64 changed in the opposite direction. The other 128 kept their previous group.

## What the experiment measured

Two runs on one Linux host paired Go servers with Go and Node.js clients. Each run included 256 initial connections and 256 ticket resumptions. Every connection used the same cipher suite, `TLS_AES_128_GCM_SHA256`. Both endpoints agreed with the group in the current server handshake throughout. The 128 errors came from applying a hypothetical reporting rule to the saved observations.

## What to check in a migration report

- Record the negotiated group for each connection alongside its network hop, resumption status and evidence source. TLS 1.3 version and cipher suite alone cannot identify the exchange.
- Count transitions in both directions. Compare individual labels with current handshake evidence before trusting the fleet percentage.
- Separate a confirmed absence of a fresh key share from missing evidence. Mark unresolved exchanges as unknown. Track certificate authentication separately.

The four transitions were equally frequent by design. The experiment cannot estimate how often these transitions occur in production. It tested a reporting assumption and demonstrated no defect in a deployed dashboard or TLS library.

[Study and results](https://github.com/edgaruribe369/ntt-conformance-results/tree/841beccdeb4bb691a21b52f076cef297cced7c05/studies/2026-12-22) · [Reproduce the TLS experiment](https://github.com/edgaruribe369/ntt-conformance-results/tree/841beccdeb4bb691a21b52f076cef297cced7c05/studies/2026-12-22/tls-study)
