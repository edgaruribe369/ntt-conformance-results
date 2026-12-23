# Information and privacy across public disclosures

[Edgar Uribe](https://github.com/edgaruribe369) · 22 December 2026 · Working papers, public edition

What changes when an observer can connect two visits? How many templates keep privacy affordable? Which parts of a message can be simulated without seeing the private input? Three mathematical studies connect these questions to finite channels and actual serialized records.

| Paper | Result and limits | Full proof | Cite |
| --- | --- | --- | --- |
| I · [Privacy Across Two Disclosures](Two-Disclosures.pdf) | At identical single-visit behavior, coordinated summaries revealed 20.9% less joint feature information than a matched distinct-output control on 1,797 digit images. This is one empirical distribution. | [LaTeX](first/main.tex) · §§3–9, 11–13 | [BibTeX](cite/Two-Disclosures.bib) |
| II · [The Cost of a Public Layout](Public-Layouts.pdf) | Under the uniform seven-bit model, 24 allowed templates first restore quadratic excess near the perfect-code endpoint. From 17 through 23 the excess has order δ^(4/3). The width of the local region is open. | [LaTeX](second/main.tex) · §§8–17 | [BibTeX](cite/Public-Layouts.bib) |
| III · [What the Proof Leaves Public](Proof-and-Metadata.pdf) | An exact criterion for one simulator across all fixed horizons. In 203,856 local record round trips, a simple private bitmap used 25 bytes with zero profile disclosure to the specified observer. The program assumes an access boundary. | [LaTeX](third/main.tex) · §§4, 8–9, 11–17 | [BibTeX](cite/Proof-and-Metadata.bib) |

[Download the complete offline kit](https://github.com/edgaruribe369/ntt-conformance-results/raw/refs/heads/main/public-disclosure/Privacy-Research-Kit.zip) · [Citation and attribution](CITATION.md) · [Literature review](PRIOR-ART.md) · [Structured records](citations.jsonld)

If you use a proof, experiment or research idea, please credit **Edgar Uribe** and cite the specific paper and section. For implementation reuse, retain the original copyright and MIT permission notice as required by the [test code license](atlas/LICENSE).

## Choosing a starting point

For an example with real data, start with Paper I, Table 2. For the mathematical threshold read Paper II, Sections 13–16. For a concrete design decision compare the formats in Paper III, Table 2. Paper III's observer sees public fields and the body's byte length. Anyone given the plaintext body can read the profile.

The three papers use different privacy criteria. Paper I measures mutual information at two times. Paper II constrains the number of labels with positive probability. Paper III minimizes a worst-case simulation distance. Its probability-of-identification interpretation uses a particular channel and uniform prior.

## Reproduce the calculations

From the extracted folder with Python 3.12, the following command runs the 13 experiment scripts and five additional partition tests using only the standard library.

```sh
python3 -B atlas/verify.py --standard-only
```

For all 16 experiments and five partition tests, use a fresh Python environment. The pinned versions match this run on Python 3.12.16. Package installation may require network access. The experiments themselves are offline.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B atlas/verify.py
```

For a single study, pass `--paper I`, `--paper II` or `--paper III`. Each experiment can also run alone. For example, python3 -B atlas/extra.py writes its JSON report to standard output. The corresponding saved file is atlas/extra-results.json. The verifier compares text fields, integer counts and rational strings exactly. For ordinary floating estimates it allows relative tolerance 1e-10 and absolute tolerance 1e-13. Reported solver gaps and LP cost comparisons have a 1e-7 absolute allowance. Each numerical script checks its own bound too. A numerical match is a check of finite examples.

## Where each claim is tested

| Paper | Files in atlas | Test |
| --- | --- | --- |
| I | prefixes.py, rigidity.py | Intersection inequalities, conditional mixtures and exact rank certificates |
| I | optimize.py | Independent weighted dual bound, with every distance available |
| I | visits.py | Matched single-visit laws, radius, worst-prior ceiling and empirical joint information on three extractions |
| II | menus.py, regular.py | Posterior feasibility, inverse columns and restricted menus |
| II | extra.py | Exact transfer probabilities and high-precision logarithms for the seven-bit expansion |
| II | caps.py | All 56 three-label menus at length three, then the three-variable reduction at lengths 3, 7 and 15 |
| II | threshold.py | Fractional cover threshold, 28,680 seven-bit code pairs and the switch at lengths 3, 7 and 15 |
| III | views.py, joint.py | Proof kernels and complete transcript comparisons |
| III | simulator.py | Ideal shares, rational price envelopes and unrestricted linear programs |
| III | repeat.py, streams.py | Occupancy counts, online prefix consistency and three dependent stream families |
| III | telemetry.py | Byte lengths, profile observability, seven mixed policies and round-trip correctness |
| III | partitions.py, test_partitions.py | Exact rational classification, prefix compatibility and 450 horizon comparisons |

## Data and assumptions

[UCI Optical Recognition of Handwritten Digits](https://doi.org/10.24432/C50P49), E. Alpaydin and C. Kaynak (1998), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The program uses scikit-learn's bundled test subset, converts the images to seven thresholded regional means and reports aggregate information values. No images are redistributed here. The remaining experiments use generated finite inputs. None tests a deployed system. The literature review separates proposed results from existing techniques.

## Work the examples before reading the proofs

1. In Paper I count the words within three flips of a seven-bit center. There are 64. How many are also within three flips of its neighbor? Fix the changed coordinate and count up to two flips in the other six. Doubling gives 44. The innermost eight words stay in both sets, so a uniform distribution on 44 cannot give them the same combined weight as a uniform distribution on 64.
2. In Paper II take the two leading costs in natural units, 6a² and 2δ²/a. Equate the derivative to zero. The result is a³ = δ²/6. Substitution yields the power 4/3. Convert to bits by dividing by ln 2. The proof also has to show that every eligible menu pays this cost.
3. In Paper III suppose the first three raw labels are identical. Repeating one equality query partitions the eight inputs into just two classes. Conditional on those labels, a uniform input can be identified correctly with probability 2/8. Three distinct raw labels would instead give four classes, hence 4/8. The average over histories depends on the label process.

## Rebuild the papers

The folders first, second and third correspond to I, II and III. Each has a self-contained main.tex and figure.pdf. A TeX installation with pdfLaTeX, Latin Modern, the AMS packages, booktabs, graphicx, geometry, xcolor, tabularx, fancyhdr and hyperref is sufficient. To redraw the figures and recompile the sources from this directory run the following in a POSIX shell.

```sh
python3 -B atlas/figures.py
for folder in first second third
do
  (cd "$folder" && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error main.tex) || exit 1
done
```

The new PDF in each folder is called main.pdf. Figure generation reads the bundled simulator-results.json. The front-page dates are fixed. PDF binary hashes may change with local fonts, TeX versions and build times.

## Status and rights

[PRIOR-ART.md](PRIOR-ART.md) gives a claim-by-claim reading list and questions that could overturn priority. These are proposals for scrutiny, with no independent external peer review. The MIT license in [atlas/LICENSE](atlas/LICENSE) applies to the original Python test and plotting code. The manuscripts and figures are outside that code license. Copyright 2026 Edgar Uribe.
