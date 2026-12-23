# Scheduling Fresh TLS Authentication

**[Second edition PDF](extension/Refresh-Capacity-v2.pdf)** · [New proofs, data and tests](extension/) · [Version 2 citation](../papers/cite/Refresh-Capacity-v2.bib)

In two replays using local post-quantum TLS byte counts, seven and four possible ticket declines erase the guaranteed peak rate advantage. A spacing rule changes the result.

## First edition

Edgar Uribe · Working paper · 23 December 2026

[PDF](Refresh-Capacity.pdf) · [LaTeX source and bibliography](paper/main.tex) · [Cite](../papers/cite/Refresh-Capacity.bib) · [Provenance](PROVENANCE.md)

**When does the cheapest schedule in bytes cost more in bandwidth?** In one ordered workload, retiming and allowing 1,088 full exchanges instead of 1,087 reduces the exact modeled minimum rate from 2,248 to 2,200 kbit/s. The first-after-expiry baseline needs 2,257 kbit/s. Two adjacent jobs explain each fixed plan's threshold. In 23 of 36 cases the expiry rule already has the optimal rate.

## Evidence and limits

- [99 local TLS handshakes](handshake.csv) were measured between OpenSSL memory BIOs. No socket or remote service was used. The configured signature names refer to the full handshake. The resumed sessions use tickets and a fresh negotiated group. A resumed exchange does not give fresh certificate authentication.
- [All 36 scenarios](field.json) use measured byte counts and release times for 10,500 Delft entanglement requests. Treating every release as a reconnect is hypothetical. [The count tradeoff](tradeoff.json) and [limiting pairs](witness.json) are offline calculations. They assume valid successive tickets, one eligible endpoint and an in-order shared byte budget. The model omits computation, lower layers, loss, round trips and concurrent traffic.
- A clock at request release bounds the time since the last full job's release. A separate completion delay is allowed. Policy changes, eligibility and actual authorization take precedence. A persistent connection can remove much of this workload.

## Reproduce

From this directory with Python 3.12 and Bash, run the first command for [37,908 rate checks](tests.json) without any external data. For the replay, download the cited archive with the second command or supply the existing file to the third. The loader verifies its SHA-256 before analysis. It runs no code from the archive.

~~~sh
bash verify.sh
python3 -B link_trace.py link.zip --download
bash verify.sh link.zip
~~~

To check the byte table as well, install a C compiler and OpenSSL development libraries with the measured groups and signatures. The reference used OpenSSL 3.5.10. Other builds or configurations can produce different byte counts. Recalibrate and rerun all calculations when the measured profile changes.

~~~sh
REMEASURE=1 bash verify.sh link.zip
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
~~~

[The queue](arrival.py) tests feasibility in linear time. [The cumulative solver](pace.py) minimizes the number of full jobs at a fixed rate. [The small reference](test_pace.py) enumerates all placements and all contiguous blocks. No traffic, secrets or certificates are distributed. [MIT](LICENSE) covers original code only. The paper and source data have separate terms.
