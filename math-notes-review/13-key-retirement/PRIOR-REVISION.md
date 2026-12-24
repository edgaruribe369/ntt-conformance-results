# Research comparison for the revised retirement paper

23 December 2026 · [Revised paper](main.pdf) · [Earlier comparison](../PRIOR-WORK-7.md)

The [original note](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) asks about specifications for an individual operation. The revision asks what a catalog can deliver over time when those operations work. No finding here changes cryptographic parameters. The review is a targeted comparison, not proof of priority.

## Pass one — what is the replacement operation?

Queries covered encrypted data key rotation, backup dependencies, scheduled and batch rewrapping, cloud ciphertext format restrictions, and key-wrap interoperability. Three observations shaped the experiment and its scope.

- [AWS KMS automatic rotation](https://docs.aws.amazon.com/kms/latest/developerguide/rotate-keys.html) and [Vault's Kubernetes KEK rotation](https://developer.hashicorp.com/vault/docs/deploy/kubernetes/kms/rotate-kek) document the distinction between changing the active version and dependence on historical versions. The decision modeled here arises when the application sets a hard deadline for an actual dependency.
- [AWS KMS ReEncrypt](https://docs.aws.amazon.com/kms/latest/APIReference/API_ReEncrypt.html) works for supported ciphertexts inside that service. Client formats can differ. [Vault transit rewrapping](https://developer.hashicorp.com/vault/tutorials/encryption-as-a-service/eaas-transit-rewrap) likewise shows that service-side migration is an existing capability. A local application measurement cannot price those services or guarantee a remote restore.
- [NIST SP 800-38F](https://doi.org/10.6028/NIST.SP.800-38F), [RFC 3394](https://www.rfc-editor.org/rfc/rfc3394.html) and the [cryptography API](https://cryptography.io/en/latest/hazmat/primitives/keywrap/) supply the established operation. The measured path includes an application catalog, version-checked commits, a new connection and validation of synthetic payloads using the destination wrapping key. No timing is presented as algorithm throughput in isolation.

## Pass two — can standard optimization explain the mathematics?

Queries covered temporal difference constraints, unit jobs with release dates and deadlines, interval demand, uncertain machine availability, the consecutive-ones property, maximum assignment under lost capacity, and the adaptivity gap in robust covering. We also compared the model with the shorter recurring intervals in [Bahraini et al.](https://doi.org/10.1109/TAC.2021.3096917) identified on the first edition.

| Prior result | What it accounts for in this revision | Question retained for review |
| --- | --- | --- |
| [Dechter, Meiri and Pearl, 1991](https://doi.org/10.1016/0004-3702(91)90006-6) | Feasibility and extremal values for difference constraints | Can observation-equivalent prefixes represent all causal choices? The recurring cohort admits a cyclic realization. |
| [Dekel and Sahni, 1984](https://www.cise.ufl.edu/~sahni/papers/convexBipartite.pdf) | Jobs with interval eligibility and integer schedules | How many protected units must be purchased before the actual service history is known? |
| [Bertsimas and Sim, 2004](https://doi.org/10.1287/opre.1030.0065) | Removing the largest contributions with a bounded loss budget | Can different bottlenecks spend that allowance separately in a lower bound? The answer depends on the contract. |
| [Bertsimas and Goyal, 2010](https://doi.org/10.1287/moor.1090.0440) | Fixed versus adaptable choices and conditions controlling their gap | Here ordinary losses are observed causally and protected purchases have two specific delivery rules. The exact pool price requires immediate activation. |

Theorem 9 applies known matrix machinery. Lemma 10 uses classical assignment and exchange arguments. The narrow result to examine is Theorem 11's pair of exact disjoint-interval formulas, including why no forecast is needed for the mobile pool. Corollary 12 gives a specific case where an earlier activation deadline restores a sharp preview threshold. The example with determinant 2 marks a failure of one relaxation. It does not imply a computational hardness result.

## Independent numerical route

[Tests](check_revision.py) construct the full observation tree without the residual formula. They compare all qualifying prefixes and recognize infeasible instances by difference constraints. Mixed-window tests instead enumerate complete assignments of individual jobs, allowing different assignments after different losses. Small matrices and the sharp gap families are checked separately. These calculations can detect discrepancies on their tested domains. They provide neither external peer review nor a formal proof verification.
