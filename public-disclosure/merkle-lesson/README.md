# The Price of One More Hash

Edgar Uribe · Guided research notes · 22 December 2026 · 10 pages

[Read the lesson](Proof-Choices.pdf) · [Run the experiment](proof_choices.py) · [Check the expected output](checks.txt)

How much can one additional digest in a Merkle proof save in the number of trees a publisher must prepare? The answer depends on which subsets people request and whether the publisher can change the order of the records.

## The seven-block example

Each block contains A, B, C and D in that order. A reader asks for D and exactly one of A or C in every block. Each proof uses one full binary tree with a trusted root and a known layout. For each maximal omitted subtree the sender supplies a single digest.

| Allowed leaf order | Fewest layouts for at most 7 digests | Fewest layouts for at most 8 digests |
| --- | ---: | ---: |
| Original order | 128 | 16 |
| One redesigned order shared by all layouts | 2 | 1 |

At fixed order, each tree can favor at most one of the two omitted sibling pairs per block. The number of extra hashes needed by a layout that makes a choice in every block is the Hamming distance between the request and the layout. Pages 3–5 use a perfect binary Hamming code to cover all 128 possible requests with 16 layouts. Pages 7–8 prove the two results for the redesigned order.

These numbers count digest slots for the specified requests. They exclude authenticating the roots, communicating layouts, preparing and updating trees, and carrying the records themselves. For unrestricted subsets, the fixed-order worst case changes to 14 hashes even with many layouts. The example makes no claim about elapsed time, cryptographic strength or the economics of a production system.

## Reproduce the counts

Use Python 3.10 or later from this folder. The experiment uses only the standard library, with public toy leaves and no network access.

~~~sh
python3 -B proof_choices.py > local-checks.txt
cmp local-checks.txt checks.txt
~~~

The script checks all 2,048 combinations of 16 layouts and 128 requests by reconstructing each SHA-256 root. The shortest proofs use seven digests for 16 patterns and eight for 112. It separately checks the redesigned order for one to eight blocks, enumerates 429 and 58,786 ordered shapes for eight and twelve leaves, and checks 135,135 eight-leaf shapes up to sibling swaps. The final test uses all 255 nonempty requests on eight leaves and all 429 ordered shapes.

The [MIT license](LICENSE) covers the original Python program. The illustrated lesson is a separate work. Cite Edgar Uribe, *The Price of One More Hash*, 22 December 2026, and the pages used. Page 10 credits the prior work.
