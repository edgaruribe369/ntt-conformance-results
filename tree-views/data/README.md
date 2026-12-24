# Historical network data

Source: S. Knight, H. X. Nguyen, N. Falkner, R. Bowden and M. Roughan, [The Internet Topology Zoo](https://doi.org/10.1109/JSAC.2011.111002), IEEE Journal on Selected Areas in Communications 29(9), 1765–1775, 2011. [Dataset](https://doi.org/10.25909/30153949) · [Pinned GraphML files](https://github.com/mroughan/InternetTopologyZoo/tree/51118849b99534f01010d885d66321433a7eef9e/graphml) · [Source license](https://github.com/mroughan/InternetTopologyZoo/blob/51118849b99534f01010d885d66321433a7eef9e/LICENSE)

These nine JSON files are adaptations by Edgar Uribe under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Each base name identifies the corresponding GraphML input. Each source_sha256 covers the original GraphML bytes. Only numeric vertices and undirected adjacency are retained. Loops, redundant parallel edges and descriptive attributes were removed. The study adds synthetic endpoint links and derives routing trees at runtime. None of the operators supplied traffic measurements or endorsed this study.

To regenerate in a disposable project copy, run python -B extract.py /path/to/graphml from the parent directory. This command replaces the nine JSON files. Run crosscheck.py on the same source directory to check hashes and topology.
