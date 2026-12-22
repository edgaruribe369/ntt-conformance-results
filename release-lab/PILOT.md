# Evaluate one model export in shadow mode

Edgar Uribe · Pilot 0.2.0

Use a local copy of a reference model and one candidate. Start with a model update whose owner can review disagreements. Keep this pilot outside the automatic promotion path until the model team has evaluated task-specific outcomes and the cost of unnecessary holds.

## 1. Define the contract

Before collecting predictions, freeze the model artifacts, tokenizer, prompt template, runtime, decoding policy, example boundaries, context lengths, masks and score positions. Use disjoint development and evaluation prompts. Decide how to treat short examples. A 99% requirement permits zero changes in a 99-token example and one in a 100-token example. The minimum trial count applies to the entire roster.

Store three files under a restricted local directory. An example roster appears below. The two prediction files have no header.

~~~json
{"evaluation_id":"holdout-7","tokenizer_id":"tokens-v3","examples":[["case-001",2048],["case-002",2048]]}
~~~

- `roster.json` contains the evaluation and tokenizer IDs and a sorted list of unique example IDs paired with scored lengths. IDs are 1 to 256 printable characters with no exterior whitespace. Use stable nonidentifying labels.
- `reference.u32` and `candidate.u32` contain top-1 token IDs in exactly the same roster order, stored as unsigned 32-bit little-endian integers. For a causal model, logits at index t−1 predict the token at index t. Use identical teacher-forced inputs in both evaluations. Exclude padding and unscored positions in the same order. A trusted collector must verify alignment before flattening.
- Files carry no position IDs. A matching count cannot establish alignment. Use the [JSONL pilot](../trained-router/gate-cli/) when position-by-position checks are necessary.

A trusted release system supplies `expected.json` independently. Its complete set of fields is listed here.

| Field | Required value |
| --- | --- |
| generation | Exact positive release generation from trusted state |
| evaluation_id, tokenizer_id | Same labels as the roster |
| reference_model, candidate_model | Lowercase SHA-256 hex strings identifying the exact artifacts or externally specified canonical manifests |
| protocol | SHA-256 of a pinned evaluation protocol including runtime and data identity |
| roster, reference, candidate | SHA-256 of the exact local roster and two prediction files, in that order |

Use actual digest values from the evaluation and release pipeline. Only the three input files are rehashed by the scorer. Verify the actual model and protocol identities independently. Never derive the expected scope from a receipt under review. The trusted caller also manages generation uniqueness and durable freshness. For a concrete local implementation see [trained_replay.py](trained_replay.py).

## 2. Compare locally

~~~sh
python3 -B release_gate.py measure --directory /path/to/inputs \
  --expected /path/to/expected.json --policy overall --parallel \
  --minimum-ppm 990000 --minimum-trials 4096
~~~

The worker is optional. Input buffers are bounded by chunk size. Roster and per-example totals are held in memory. The default chunk covers 262,144 positions. The tool compares the same bytes it hashes and returns no measurements on a digest mismatch. Restrict the evaluation directory to trusted regular files.

| Exit | Meaning |
| ---: | --- |
| 0 | The selected rule met the target |
| 1 | The selected rule fell below target |
| 2 | Invalid files, inputs or verification |
| 3 | Fewer than the required number of total positions |

Require an explicit trusted mode and the expected policy. Never use demo output to approve a release. Unexpected process failures are unresolved.

## 3. Issue and verify a summary

The issuer API receives live private key objects under the caller's control. The illustrative Python below assumes `trusted_scope`, `ed_signer` and `ml_signer` already came from that service. There is no key provisioning or signing service in the command line.

~~~python
from pathlib import Path
from release_gate import measure, sign

profile = measure(Path("inputs"), trusted_scope, parallel=True)
receipt = sign(profile, trusted_scope, (ed_signer, ml_signer))
with Path("release.bin").open("xb") as output:
    output.write(receipt)
~~~

A separate verifier needs the exact expected scope and two independently provisioned raw public keys, 32 bytes for Ed25519 and 1,952 bytes for ML-DSA-65. Both signatures are mandatory.

~~~sh
python3 -B release_gate.py verify --receipt release.bin --expected expected.json \
  --ed-public trusted-ed.pub --ml-public trusted-ml.pub \
  --policy every-example --minimum-ppm 990000 --minimum-trials 4096
~~~

Signatures cover a fixed domain prefix followed by compact, key-sorted, ASCII JSON. The envelope concatenates 64 Ed25519 bytes, 3,309 ML-DSA-65 bytes and the body. The consumer recomputes the aggregate counts and agreement histogram from the signed triples of length, changed positions and frequency. The two supported decisions are pooled agreement and requiring every example to meet the cutoff. Changing the consumer policy leaves the evidence intact. Store the chosen policy and operator decision in an independent audit record.

The format verifies who approved a statement under configured keys. The issuer can still misreport measurements. A verifier needing independent assurance must replay the model evaluation. No prompt text or individual token IDs appear in the receipt, but rare lengths, counts, digests and identifiers can be sensitive. The receipt is unencrypted. Limit access and retention.

## 4. Decide whether the check is useful

Record which cases switch a decision, then inspect representative disagreements under the team's access rules. Compare exact task answers, negatives that matter to users, compute overhead and latency. Repeat on new prompts and a second deployment environment. A change in a predicted token is neither a demonstrated customer harm nor a security finding. A passed gate cannot establish model safety.
