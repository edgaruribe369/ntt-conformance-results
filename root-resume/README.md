# How Many Bytes of a Root Update Should Survive an Interruption?

**Edgar Uribe** · Working paper · 24 December 2026

[PDF](paper/Root-Resume.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [HTTP replay and archive provenance](HTTP-REPLAY.md) · [Citation](CITATION.cff)

The planner computes the least persistent partial payload that lets a TUF client catch up to a named root by a specified deadline. The prefix holds untrusted bytes for the next root only. Every complete root still goes through the ordinary verifier. The model includes both missed contacts and modes that clear partial storage.

- The classical production archive needs **172 bytes** of retained prefix on one modeled calendar, or **787 bytes** if a missed contact clears it.
- In the signed ML-DSA-65 fixture, **602 bytes** of retained prefix make the direct plan feasible under the modeled outage budget. That changes the smallest feasible signed root chain from **59,476** to **36,702** serialized bytes.
- The local HTTP-message replay reconstructed published Sigstore root files in order. It repeated all **322** modeled contact orders across production and staging archives and independently recovered their all-order thresholds.

These are exact results for the specified models. The fixture does not install into a TUF client or measure production traffic, storage overhead or latency. Actual prefix storage includes identity and recovery records. Verification buffers and trusted metadata have separate budgets.

## Reproduction

Run with Python 3.12 or newer and assertions enabled.

```sh
sh test.sh
```

The tests compare the inverse recurrence to an independent byte-level oracle, exhaustive mode and window permutations, and the single-file formula. They reproduce `results.json` and exercise local HTTP response assembly. To replay every contact order using the actual archived file bytes, use the [pinned archive instructions](HTTP-REPLAY.md). The upstream archive files are not included.

The signed file sizes and evidence for the old and new authorization thresholds are pinned in the [root rotation](../root-rotation/) and [root window](../root-windows/) experiments. The planner does not sign roots or change policy. It can compare staging choices before issuance.

The original code is MIT-licensed. The manuscript, archived file size records and replay outputs are separate. Upstream material retains its own terms.
