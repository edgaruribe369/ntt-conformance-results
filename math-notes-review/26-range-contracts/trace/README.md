# SQLite read-only experiments for Paper 26

The C harness opens an immutable database through SQLite's [virtual file system interface](https://www.sqlite.org/vfs.html). Its [xRead method](https://www.sqlite.org/c3ref/io_methods.html) requests bytes from a local parent. It accepts only the supplied fixture and fixed SELECT statements. It never contacts a network or reads a production database.

## Run the checks

Use a full checkout, Python 3.11 or later with assertions enabled, and this directory. The offline command recomputes each SQL answer from Papers 20, 22 and 24 and checks the observed calls, ciphertext counts and cache requirements.

```sh
python3 -B verify.py
```

Rebuilding the database and rerunning the authenticated VFS additionally requires a C11 compiler named `cc`, SQLite headers and library, and Python with [cryptography](https://cryptography.io/en/latest/hazmat/primitives/aead/). The tested versions are recorded in [versions.json](versions.json) and [lab-versions.json](lab-versions.json). Different SQLite versions can change the physical file, page count and read sequence. The program deliberately stops on incompatible sizes. Keep separate results if the paging behavior changes.

```sh
t=$(mktemp -d)
python3 -B capture.py "$t/plain"
python3 -B lab.py "$t/live"
cmp reads.csv "$t/plain/reads.csv"
cmp answers.csv "$t/plain/answers.csv"
cmp lab.csv "$t/live/lab.csv"
```

Each run creates a fresh local fixture. An unencrypted reference and each encrypted trial must return identical SQL results and offsets. Each layout and reuse policy uses an independent key, a random file identifier and exactly one seal per chunk index. The temporary files are disposable. Saved results contain public aggregate records, offsets, metadata and counters. The fixture provides no deployment key lifecycle, update mechanism, or rollback protection.

## Reading the evidence

- [fixture.py](fixture.py) builds the database. [reader.c](reader.c) runs 384 fixed queries. [capture.py](capture.py) checks against direct CSV sums and records [all calls](reads.csv) and [aggregate answers](answers.csv).
- [fit.csv](fit.csv), [shift.csv](shift.csv) and [holdout.csv](holdout.csv) give the page intervals touched by each call, starting with page zero and excluding the right endpoint. The first 100-byte header read of each query touches a whole page for layout pricing. It still returns only 100 bytes.
- [lab.py](lab.py) serves each request from a temporary encrypted copy. [lab.csv](lab.csv) contains all 81 design, reuse and workload combinations. The three modes reopen each call, keep the most recent decrypted chunk, or retain every touched chunk until that query ends. The peak covers retained chunk payload only. Input bytes include the tags. Operating system traffic, SQLite cache, IPC, metadata, transient allocations and CPU time are outside these counts.
- [appendix.tex](appendix.tex) explains why the two caches agree on these actual reads and gives a ranking reversal. The fully controlled range queries exercise a real SQLite installation. They cannot stand in for a customer trace or estimate production speed.

SQLite integrations have extensive precedents including [SQLite3 Multiple Ciphers](https://utelle.github.io/SQLite3MultipleCiphers/docs/architecture/arch_vfs/) and [sqlite_web_vfs](https://github.com/mlin/sqlite_web_vfs). The harness tests the accounting assumptions of this paper.
