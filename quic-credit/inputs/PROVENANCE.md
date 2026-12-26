# Historical chain inputs

The source is the [Amazon Trust Services demonstration certificates preserved by the rustls webpki project](https://github.com/rustls/webpki/tree/65b61256cecb2c8252bdc847dd383814f17fae0f/tests/amazon), pinned to commit 65b61256cecb2c8252bdc847dd383814f17fae0f. The upstream [test description in code](https://github.com/rustls/webpki/blob/65b61256cecb2c8252bdc847dd383814f17fae0f/tests/amazon.rs) and [list of demonstration hosts](https://github.com/rustls/webpki/blob/65b61256cecb2c8252bdc847dd383814f17fae0f/tests/amazon/download_demo_certs.sh) document the selection. Use only the archived files. No live connection to these hosts is needed.

The study uses all 12 leaf files named {expired,revoked,valid}.rootca{1,2,3,4}.demo.amazontrust.com.cer at that revision. The eight matching intermediates are e2m02.cer, e2m03.cer, e3m02.cer, e3m03.cer, r2m02.cer, r2m03.cer, r4m01.cer and r4m02.cer. Upstream terms apply to the source materials. This project supplies measurements, source digests and original extraction code only.

To regenerate the CSV using Python cryptography (tested with 50.0.0), point the script at the local directory of the pinned DER files.

```sh
python3 -B chains.py /path/to/webpki/tests/amazon | cmp - chains.csv
```

The script checks SHA-256 digests and DER round trips and pairs each leaf by matching its issuer to exactly one intermediate subject. It verifies all 12 leaf signatures against those intermediates. The issue_date column is the UTC notBefore date. The four issuing families are RSA-2048, RSA-4096, ECDSA P-256 and ECDSA P-384. Combined leaf and intermediate DER lengths range from 1,885 to 3,705 bytes before TLS framing. Roots are omitted.

These are reconstructed pairs from a single provider's historical demonstration series. They do not establish which certificates a client saw in a handshake, current trust, revocation status, live server behavior or population frequencies. The three labels are filenames inherited from upstream. No connection logs, private keys or message content are required.

## Length-only templates

The metadata script reads the same pinned files. Run the following offline checks alongside the chain extraction.

```sh
python3 -B metadata.py /path/to/webpki/tests/amazon | cmp - metadata.csv
python3 -B metadata.py --terms /path/to/webpki/tests/amazon | cmp - terms.csv
```

The terms CSV gives byte lengths for 24 certificate roles (20 distinct fixtures). In each row, der equals the sum of cert_head, tbs_head, spki, inner_alg, outer_alg, sig_bit_string and rest. The two headers count only the tag and length octets of Certificate and TBSCertificate. Each other named deduction includes its complete encoding, including the unused-bit count octet for the outer signature BIT STRING. Both historical headers are four bytes. The two algorithm identifiers are 12 bytes each for the ECDSA fixtures and 15 bytes each for the RSA fixtures. The SPKI lengths are 91, 120, 294 and 550 bytes. The signature BIT STRING lengths are 74–75, 105–107, 261 or 517 bytes.

The rest column sums the complete version, serial number, issuer, validity, subject and extension fields. The script checks direct DER reserialization, exact TBSCertificate bytes, matching algorithm identifiers, the independently exported SubjectPublicKeyInfo and the raw certificate signature. The 12 combined remainders span just 1,489–1,498 bytes, so the original chain-size spread does not imply broad diversity after replacing the algorithm-dependent terms.

These counts freeze the lengths of all extensions, including any embedded timestamps and key identifiers. Real reissuance may change those lengths, semantics and profiles. Recompute the two outer sequence headers when projecting a different certificate format. A projection based on these lengths creates no certificate, authenticates no identity and cannot predict compressibility from lengths alone.
