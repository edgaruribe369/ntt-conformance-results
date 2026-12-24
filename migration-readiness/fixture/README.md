# Mixed-version post-quantum TLS readiness: local measured fixture

**Edgar Uribe · Original code MIT · December 24, 2026**

This fixture tests real TLS 1.3 library behavior for explicitly configured
client/server policy combinations, not public systems. Every handshake uses
OpenSSL 3.5.10 and paired memory BIOs; there are **no sockets or external
targets**. Fresh classical and PQ key pairs and two synthetic trust roots
are generated entirely in process memory per trial. Nothing containing key
material or TLS transcripts is persisted. These are synthetic configuration
experiments, not real-world deployment, vulnerability discovery, cryptanalysis,
or an assurance claim for OpenSSL or production systems.

## Configuration knobs

Each endpoint has independently configurable key exchange (KEX) and server
authentication settings. For a client, authentication means verifying the
server certificate and supported TLS signing algorithms, not client
authentication. For a server, authentication means available certificate
credential(s) and TLS signing algorithms.

| Label | KEX group list | Authentication signature list; credentials / trust |
|---|---|---|
| L (legacy) | X25519 | ecdsa_secp256r1_sha256; synthetic ECDSA P-256 root and leaf |
| T (transition, PQ-first) | X25519MLKEM768:X25519 | mldsa65:ecdsa_secp256r1_sha256; both credential/trust types |
| P (PQ-required) | X25519MLKEM768 | mldsa65; synthetic ML-DSA-65 root and leaf |
| W (alternative dual-support) | X25519:X25519MLKEM768 | ecdsa_secp256r1_sha256:mldsa65; same sets as T, reversed list order |

W is an **alternative transition configuration**, not a monotonic stage.
Credentials are independently generated ML-DSA-65 and ECDSA P-256 two-certificate
chains: each root signs a same-type leaf with exact fixture hostname
`local-migration-fixture.invalid`, and each client trusts only the synthetic
root(s) prescribed by its authentication profile. Neither the system root store
nor application network is used. TLS 1.3 min/max, cache disabled, no ticket,
no early data, new context and TLS connection for every measured cell.
Full-certificate verification plus hostname verification is required,
with an independent explicit check of each leaf and root certificate signature.
A root self-signature is not what establishes trust: the fixture's trust
anchor is locally specified. Application data exchange independently checks
both directions after handshake; this is not an application-protocol test.

### Measurement interpretation

- **Available:** successful handshake, trusted two-certificate chain for
  the synthetic hostname, fresh non-resumed session, and both application
  data records reproduced exactly.
- **Hybrid KEX:** available, and actual negotiated group observed via
  `SSL_get0_group_name` is X25519MLKEM768. Group selection is not an
  authentication guarantee.
- **PQ authentication evidence:** available, and actual TLS CertificateVerify
  scheme from `SSL_get0_peer_signature_name` is mldsa65, both verified
  chain certificate public keys are ML-DSA-65, and both certificate
  signature algorithms are ML-DSA-65. This concerns the synthetic server
  authentication path only; it does not certify client's identity, trust
  store lifecycle, revocation, certificate issuance, implementation
  correctness, operational keys or any real organization's security.
- **Joint policy class:** hybrid KEX AND PQ authentication evidence. This
  is a model requirement chosen for this research, not a universal new
  TLS standard or a proof of quantum resistance.

No downgrade is induced: W and T differ by explicit configured order.
OpenSSL's actual behavior may vary by release or settings, so the chosen
result is measured independently of whether both options are supported.
Unknown, untested or differently configured implementations must not be
inferred to have the same outcomes.

## Results

Baseline: all 3x3 KEX/auth profiles on each endpoint, i.e. 81 cells,
five repetitions with fresh credentials per repetition (405 total).

| Outcome | Observations |
|---|---:|
| No handshake | 160 |
| Available classical KEX + ECDSA | 45 |
| Available hybrid KEX + ECDSA | 60 |
| Available classical KEX + ML-DSA | 60 |
| Available hybrid KEX + ML-DSA | 80 |

Thus 245 available handshakes, 60 hybrid with classical authentication
and 60 classical KEX with PQ authentication. Supporting one PQ dimension
cannot substitute for testing the other. Synchronized stages L, T, P
(set KEX and auth to the same stage) give the measured matrices, with
rows client and columns server:

| | L | T | P |
|---|---:|---:|---:|
| L availability | 1 | 1 | 0 |
| T availability | 1 | 1 | 1 |
| P availability | 0 | 1 | 1 |

| | L | T | P |
|---|---:|---:|---:|
| L joint policy evidence | 0 | 0 | 0 |
| T joint policy evidence | 0 | 1 | 1 |
| P joint policy evidence | 0 | 1 | 1 |

All 81 baseline distinct cells agree with the independent verifier's
explicit policy fixture contract; repeated outcomes are identical.

Extended alternate-priority test: all 16 KEX/auth profiles (L/T/P/W
independently) on each endpoint, 256 cells x five repetitions = 1,280.
300 unavailable; 245 each of four available KEX/auth combinations
(classical/classical, hybrid/classical, classical/ML-DSA, hybrid/ML-DSA).
This experiment **contains the baseline configurations again** and should
not be counted as disjoint unique configurations. Same-set T/T, T/W,
W/T and W/W all support both algorithms. In the measured build:

| Client / server stage | Negotiated KEX | Negotiated TLS signing |
|---|---|---|
| T/T | X25519MLKEM768 | mldsa65 |
| T/W | X25519MLKEM768 | mldsa65 |
| W/T | X25519 | ecdsa_secp256r1_sha256 |
| W/W | X25519 | ecdsa_secp256r1_sha256 |

The W case is neither a reported vulnerability nor an attack. It shows
different configured, supported negotiation policies produce different
measured readiness states even where capability sets match.

## Reproduce locally

Prerequisites: OpenSSL 3.5.10 C headers/library and supported group and
signature types, C compiler, pkg-config, Python 3.

```sh
sh reproduce.sh
```

No package installation or networking occurs in the script. It creates a
temporary build under the project directory, compiles locally, executes
both matrices, runs `verify.py` independently over fresh observations, compares
CSV/JSON and log bytes against committed artifacts, and removes the build
automatically. Our fresh randomized credential re-run reproduced every
artifact byte-for-byte. It will deliberately fail the byte comparison
on a differing build or changed results; interpret that as requiring
revalidation, not a security incident. No raw packet data, keys, certificates,
signatures or timing values are recorded. Use the machine-readable
`matrix.json` and `priority_matrix.json` for contract planning; consult
the raw CSVs for individual test cells. `run.log` and `priority_run.log`
capture the actual OpenSSL runtime and test counts. No externally powered
runner used.

## Primary technical documentation

- OpenSSL 3.5 group configuration and negotiated group retrieval:
  https://docs.openssl.org/3.5/man3/SSL_CTX_set1_curves/
- Actual signature scheme used by peer to sign handshake:
  https://docs.openssl.org/3.5/man3/SSL_get_peer_signature_nid/
- Supported certificate key types and use of different certificates:
  https://docs.openssl.org/3.5/man3/SSL_CTX_use_certificate/
- Peer certificate verification result:
  https://docs.openssl.org/3.5/man3/SSL_get_verify_result/
- Nonblocking handshake operation:
  https://docs.openssl.org/3.5/man3/SSL_do_handshake/
- Paired in-memory BIO transport:
  https://docs.openssl.org/3.5/man3/BIO_s_bio/
- NIST FIPS 203 (ML-KEM): https://csrc.nist.gov/pubs/fips/203/final
- NIST FIPS 204 (ML-DSA): https://csrc.nist.gov/pubs/fips/204/final

These standards specify primitives; this fixture is not FIPS validation,
an analysis of their security, or a proof of TLS security or universal
interoperability. The hybrid and certificate handshake outcomes are
actual local library measurements, whereas any service graph, upgrade
schedule, or adversarial/unavailability budget derived from them is a model.
