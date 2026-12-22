# Verify one component from a signed model release

Edgar Uribe · MIT · Offline research prototype

The publisher signs the quantization settings, quality threshold, measured counts and inventory of independently sealed components together. A consumer with a trusted policy and one record key can check that release and restore just the selected component.

**The score is an issuer assertion.** Signatures establish who approved the claim under the configured trust keys. They cannot establish that a signer reported honest counts, that evaluation data were representative, or that a declared quantizer produced those bytes. For independent assurance, re-evaluate the exact restored payload against a separately pinned evaluation set and check the component format before loading it.

## Run locally

Use Python 3.12 and `cryptography==50.0.0`. Run these commands from the directory containing `delivery/`.

~~~sh
python3 -B -m delivery.delivery
python3 -B -m unittest -v delivery.test_delivery
~~~

The demonstration uses synthetic payloads and illustrative counts. It prints only an aggregate receipt. Keys and records stay in memory. The ten tests include independently encoded fixtures, independent decoding of the publisher's output, threshold boundaries, both signature requirements, selection, freshness and record isolation. They run on the same host and library.

## Integrate a measured gate

~~~python
from delivery.delivery import Policy, Spec, Score, generate_signers, publish, open_component

policy = Policy(
    owner="release-team", consumer="offline-site", model="router-v1", generation=7,
    components={
        "router": Spec({"format": "q1", "widths": [4, 6, 8, 6, 8, 4]}, 65536),
        "vocab": Spec({"format": "raw"}, 4096),
    },
    gate_component="router", metric="top1_agreement", evaluation_id="heldout-v1",
    minimum_ppm=990000, minimum_trials=100, selectable=("router",),
)
signers, trusted = generate_signers()  # Local demonstration only
payloads = {"router": b"router fixture", "vocab": b"vocabulary fixture"}
manifest, records, keys = publish(policy, payloads, Score(99, 100), signers)
raw = open_component(policy, "router", manifest, records["router"], keys["router"],
                     trusted, minimum_generation=7)
assert raw == payloads["router"]
~~~

Substitute the exact evaluated component bytes and actual success and trial counts. The consumer checks the signed policy against its own complete policy, including the specific generation. It requires enough trials and checks `passed * 1_000_000 >= minimum_ppm * trials` with integers. Quality refers only to the named gate component and metric. Size bounds apply to plaintext bytes. The optional selection tuple narrows allowed component names. With no tuple the policy permits all listed names. A rejected release raises `ReleaseError`.

**Freshness comes from the caller.** Supply a positive minimum generation from independently maintained, trusted state for this deployment. Never derive it from the received manifest. Equality allows rereading the same release. To require strict progress use the previous accepted generation plus one. The prototype stores no counter and cannot resolve conflicting releases using the same generation. Assign a unique generation per release and update durable freshness state atomically with activation.

## Format and operating limits

- The 256 KiB maximum manifest is compact ASCII JSON with sorted keys. The body contains the schema, complete policy, score and per-slot byte counts and SHA-256 digests of sealed records. Both Ed25519 and ML-DSA-65 independently sign the same domain-prefixed body. The consumer checks both on every call with externally provisioned public keys.
- Each record contains a 12-byte nonce, AES-256-GCM ciphertext and a 16-byte tag. Each gets a different random key. Associated data binds the schema, policy, score and slot. The requested record must match its signed length and digest. A successful partial read says nothing about availability or decryptability of the other records.
- Treat policy and nested settings as trusted, immutable configuration. Quantization descriptors support nonempty dictionaries and lists, printable strings and signed 64-bit integers. The caller defines their application semantics. Avoid private labels because the manifest exposes the entire inventory, sizes, specifications and evaluation metadata.
- Keep signing keys separate from the consumer. Provision only authorized component keys through a separate trusted mechanism. The example returns all keys to the publisher for local testing. It supplies no key distribution, durable storage or model runtime. A policy, generation or score change requires rebuilding the sealed release. Stage all required components from the same manifest before atomic activation.
