# Prior work on authenticated range reads and partitioning

**Working paper 23 · 23 December 2026 · Literature search record**

The question is how to place a fixed number of variable, independently authenticated chunks when a representative demand schedule is available and every aligned request must satisfy an additive excess-input bound. The proposed results concern layout costs under an assumed read interface. They do not specify a cryptographic primitive.

## Pass one · Formats, APIs and deployed storage concepts

Searches included “seekable Streaming AEAD segment size”, “random-access authenticated encryption”, “AWS Encryption SDK frame additional authenticated data”, “encrypted file systems chunks random read”, “AESGCM appended tag” and “chunked encryption random access record size”.

| Source | What is already established | Effect on this study |
|---|---|---|
| [Google Tink streaming AEAD](https://developers.google.com/tink/streaming-aead) and [AES-GCM-HKDF details](https://developers.google.com/tink/streaming-aead/aes_gcm_hkdf_streaming) | Segmented encryption, a configured segment size and specific treatment of the header and final segment. | The paper assumes authenticated records and explicitly accounts for a fixed charge. Its variable lengths do not describe Tink's wire format. |
| [AWS Encryption SDK format](https://docs.aws.amazon.com/encryption-sdk/latest/developer-guide/message-format.html) and [body AAD](https://docs.aws.amazon.com/encryption-sdk/latest/developer-guide/body-aad-reference.html) | Framing and authenticated metadata including the message identity, sequence and content length. | Binding file identity and position is established engineering practice. The synthetic exercise uses its own in-memory manifest and does not claim SDK compatibility. |
| [C2SP chunked encryption](https://c2sp.org/chunked-encryption) | The development text specifies fixed 16 KiB chunks, a shorter final chunk and a mapping for random access. | Arithmetic offset lookup is an advantage of equal chunks. A comparison ignoring the cost of a variable index can overstate a benefit. |
| [N. Sullivan, Random-Access Authenticated Encryption, draft 04](https://datatracker.ietf.org/doc/draft-sullivan-cfrg-raae/04/) | An Internet-Draft defining an indexed-segment primitive and construction. It is work in progress. | Random-access authenticated encryption itself is established prior work. The layout question here starts with an available authenticated read operation. |
| [C. Zeidler and M. R. Asghar, CloudEFS](https://www.cs.auckland.ac.nz/~clemens/page/publications/Zeidler-2016-CloudEFS.pdf) | Encrypted file storage organized around chunks and containers. | The lab isolates a small read-only component. It does not model a complete filesystem with updates and version history. |
| [PyCA authenticated encryption API](https://cryptography.io/en/latest/hazmat/primitives/aead/) | AESGCM accepts additional data and returns ciphertext with its 16-byte tag. | The lab uses fresh keys per immutable test file and seals each index once. Byte counts include the tag. |
| [RFC 8188](https://www.rfc-editor.org/rfc/rfc8188.html) | A record-based encrypted content coding with its own padding and framing requirements. | Transferring the formulas to a format with padding requires new accounting. |

The test is a research fixture. Do not change a standardized format's segment lengths or use these local records as a deployment format. Adoption would require separate design and review of indexing, version selection, key management, access-pattern exposure and deployment compatibility.

## Pass two · Related optimization and counting problems

The second pass dropped the encryption terminology where possible. Search families included “optimal chunking multidimensional arrays workload”, “variable size range partitions dynamic programming read amplification”, “interval query overfetch bounds”, “optimal partitioning of sequences minimax”, “binary interval search endpoints intersection count”, “Monge inequality segmentation” and “Helly theorem intervals”.

1. [Otoo, Rotem and Seshadri, Optimal Chunking of Large Multidimensional Arrays for Data Warehousing](https://doi.org/10.1145/1317331.1317337), DOLAP 2007, pp. 25–32, addresses expected chunk count for workload-driven array access with fixed chunk shapes. The distinction in Paper 23 is a variable one-dimensional partition with a byte charge and a simultaneous guarantee for every possible range.
2. [Manne and Sørevik, Optimal Partitioning of Sequences](https://doi.org/10.1006/jagm.1995.1035), Journal of Algorithms 19(2), pp. 235–249, 1995, studies minimization of the cost of the most expensive interval in a sequence partition. Our bound concerns requests whose endpoints may lie in two distinct chunks. Its tag cost depends on their separation. Limiting each individual chunk does not by itself give the sharp bound.
3. [Layer, Skadron, Robins, Hall and Quinlan, Binary Interval Search](https://doi.org/10.1093/bioinformatics/bts652), Bioinformatics 29(1), pp. 1–7, 2013, counts intersections using separate sorted endpoint lists. Paper 23 uses this familiar identity to price all candidate chunks. No novelty is claimed for counting by endpoints.
4. [Optimal Column Layout for Hybrid Workloads](https://www.vldb.org/pvldb/vol12/p2393-athanassoulis.pdf) discusses range partitions, including the separate effects of first, last and intervening partitions. The observation that interior payload is useful has natural precedents in database layout.
5. The intersection of pairwise intersecting intervals is the elementary one-dimensional Helly property. The paper proves the needed fact directly. Additive segment optimization by dynamic programming, the Monge inequality and weighted sums of constraints are standard techniques. We make no priority claim for these methods.

## Claim boundary

The candidate contribution for review is the combination of the following statements under the stated fixed-charge model.

- With alignment larger than the variation in tag count, the sharp additive bound depends on whether the page count leaves a remainder of zero, one or at least two when divided by the chunk count.
- A weighted pairing argument supplies a capacity upper bound. A half-integer center construction attains its rounded integer value when the cell charge equals the tag charge and there is no active length cap.
- At most `k × M` upper-limit vectors suffice for a universal range guarantee. A separate case for one unusually large chunk is needed. The resulting optimizer prices layouts from marginal counts and is checked independently by a prefix-maximum recurrence.

Neither search establishes first discovery. Other terminology in array storage, geometric optimization, segmentation or file systems may lead to equivalent results. The finite tests address the stated mathematics and fixture, leaving independent review and validation on deployment workloads open.
