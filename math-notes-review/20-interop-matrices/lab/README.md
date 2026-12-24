# Five-interface interoperability lab

**Which records both open correctly and satisfy the receiver’s application policy?** Each writer emits 64 synthetic AES-256-GCM envelopes. Each of the five readers opens all 320 envelopes. This checks all 25 ordered routes, including five self-reads. The same reads support two decisions.

1. Did the authenticated operation complete and return the exact original bytes?
2. After that check, is the authenticated application generation high enough for this reader’s assigned policy?

All 1,600 reads returned the expected bytes, totaling 2,436,900 payload bytes with repetitions. We deliberately assigned different generation requirements. They excluded 306 of the same reads, leaving 1,294 eligible. The exclusions come from the test design. They provide no estimate of operational rejection rates or library defects.

## Results

The matrix records **below-floor counts out of 64**. Row and column identifiers in [observations.csv](observations.csv) start at zero and follow this order.

| Writer ↓ / reader → | 0 · PyCA | 1 · Node crypto | 2 · Node WebCrypto | 3 · Java JCE | 4 · Swift CryptoKit | Total |
|---|---:|---:|---:|---:|---:|---:|
| 0 · PyCA | 1 | 3 | 6 | 11 | 20 | 41 |
| 1 · Node crypto | 2 | 7 | 13 | 16 | 23 | 61 |
| 2 · Node WebCrypto | 3 | 10 | 12 | 18 | 26 | 69 |
| 3 · Java JCE | 4 | 6 | 14 | 22 | 23 | 69 |
| 4 · Swift CryptoKit | 5 | 9 | 12 | 16 | 24 | 66 |
| Total | 15 | 35 | 57 | 83 | 116 | 306 |

Five interfaces are represented. The Node calls use two APIs from the same runtime. Some adapters share an OpenSSL lineage. WebCrypto here runs inside Node. This is a local compatibility exercise with no browser or external service. It does not establish general implementation correctness or evaluate cipher strength.

## Check the recorded evidence

From this directory, run the standard-library auditor with Python 3.11 or later.

```sh
python3 -B verify.py
```

It checks the exact set of ordered triples (writer, reader, case), input lengths, generation assignment, thresholds and both outcomes. It derives generations from cumulative rejection counts independently of the runner’s histogram expansion. It also tests how the auditor handles a missing row, a duplicate, a flipped policy outcome and a row lacking authentication. These tests alter an in-memory report only. The saved evidence cannot repeat encryption or independently prove a successful read. For that, run the full test.

## Run the live fixture again

Use a macOS machine with Swift and CryptoKit, a JDK including `javac`, Node.js, and Python with the `cryptography` package. [versions.json](versions.json) records the exact tested versions. The run used Python 3.12.14 and cryptography 50.0.2, Node 26.15.0, OpenJDK 21.0.11 with SunJCE, and Apple Swift 5.10 on macOS 15.6. The runner needs no service credentials or network connection.

```sh
tmp=$(mktemp -d)
python3 -B run.py "$tmp/trial"
python3 -B verify.py "$tmp/trial"
cmp observations.csv "$tmp/trial/observations.csv"
```

The output directory must be new. Envelopes, keys, nonces, payloads and padding are generated afresh. Only the nonsecret labels and result flags are saved. The CSV should compare equal if the same cases pass. The software version record may change. The runner compiles Java and Swift in temporary storage. Run only the supplied local synthetic fixture. It transfers temporary test material through child-process pipes and provides no production key-management or memory-erasure guarantees.

A compile error, read error, malformed response, missing output or incorrect plaintext stops the run. The runner writes a completed report only after all reads succeed. A stopped run is incomplete. Do not turn an absent CSV into a matrix of zero errors.

## Contract

- Each writer-case pair uses a fresh random 32-byte key, 12-byte nonce and random plaintext. Payload length zero is included. Each writer uses 32 lengths twice, from zero to 8,193 bytes, including the boundaries around 16, 32, 64, 256, 512, 1,024, 2,048, 4,096 and 8,192 bytes.
- The adapter interface keeps the nonce separate and appends a 16-byte tag to the ciphertext. Associated data contains the four-byte label `GCM1`, one-byte writer and case identifiers, a two-byte generation and a four-byte payload length. Integers use big-endian order. Random padding extends the 12-byte header to 12, 15, 16, 17, 31, 32, 33 or 129 bytes.
- The harness assigns writer generation counts for versions 1 through 6 as `(1,2,3,5,9,44)`, `(2,5,6,3,7,41)`, `(3,7,2,6,8,38)`, `(4,2,8,8,1,41)` and `(5,4,3,4,8,40)`. Expand each row in ascending generation order. For writer $w$ and case $i$, select the zero-based element $(19i+7w)\bmod 64$. Since 19 is odd, each row visits all 64 positions exactly once.
- The common harness checks the authenticated generation against the floor $2+r$ for reader $r$. This rule belongs to the synthetic application. The library itself sees ordinary associated data. The design implies monotone rows of below-floor counts. The fixed assignment fully specifies the expected matrix. To test recovery from partial reports, withhold that assignment from the decoder and use the paper’s stated admissible table family.
- Each row reports writer, reader, case, payload length, associated-data length, generation, floor, successful authenticated open, exact byte comparison and eligibility. The last three are binary. The runner checks the message and associated-data fields before recording eligibility.

## Adapter references

| Test source | API reference |
|---|---|
| [run.py](run.py) | [PyCA AESGCM](https://cryptography.io/en/latest/hazmat/primitives/aead/#cryptography.hazmat.primitives.ciphers.aead.AESGCM) |
| [node.cjs](node.cjs) | [Node crypto](https://nodejs.org/api/crypto.html) and [Node WebCrypto](https://nodejs.org/api/webcrypto.html) |
| [Fixture.java](Fixture.java) | [Java SE 21 Cipher](https://docs.oracle.com/en/java/javase/21/docs/api/java.base/javax/crypto/Cipher.html) |
| [Fixture.swift](Fixture.swift) | [Apple CryptoKit AES.GCM](https://developer.apple.com/documentation/cryptokit/aes/gcm) |
