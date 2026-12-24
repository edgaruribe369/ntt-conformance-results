# How Many Nonces Must a Restartable Writer Reserve?

**Paper 21 · Edgar Uribe · 23 December 2026 · Working paper pending author and independent review**

[Paper, 13 pages](main.pdf) · [LaTeX](main.tex) · [Two prior-work reviews](PRIOR-WORK.md) · [Planner](planner.py) · [Recorded trials](data/observations.csv) · [Offline verifier](verify.py)

A restarting writer abandons the remainder of every interrupted grant of sequence numbers. This study asks how much it must reserve to complete a finite job with limited opportunities to write the next high endpoint.

**Result.** For the stated worst-case contract, a predetermined list of grant sizes matches a scheduler that can reorder the slots and learns every interruption type and progress count. A guarantee made before an exit can matter substantially. With 12 unequal slots and 1,027 required completions, the minimum is 1,697 positions under the mixed contract below. Allowing all five exits immediately raises it to 2,122.

## Plan a job

Run the commands from this folder with Python 3.11 or later. The planner and the offline verifier use only the standard library.

```sh
python3 -B planner.py 1027 '[18,160,160,32,240,240,240,240,240,240,240,240]' '[[0,0,0],[0,16,32,48,64]]' --inverse-budget 1700
```

The first number is the target. The first list contains the maximum grant for each reservation opportunity. The nested lists are alternative profiles for the **entire** job. Each number in one profile permits an interruption after at least that many completions within the affected grant. The interruptions can fall on any grants in any order, at most once per grant. Use zero for every unrestricted exit. Use `[[]]` for uninterrupted operation.

The example covers either three arbitrary exits or up to five exits with guaranteed progress floors of 0, 16, 32, 48 and 64. A planned yield may have a positive floor if the supervisor can enforce it. A historical average cannot establish a floor. If several types of exit can all occur, include the combined profile.

The output lists all grant sizes, individual cost thresholds and minimum progress under each profile. Here the grants guarantee 1,199 and 1,027 completions respectively. The optional inverse result of 11 slots uses a **separate uncapped model** with a 1,700-position budget. It does not supersede the 12-slot calculation with unequal limits.

Try two boundaries.

```sh
python3 -B planner.py 10 '[10,10,10,10,10]' '[[0,0]]'
python3 -B planner.py 1091 '[18,160,160,32,240,240,240,240,240,240,240,240]' '[[0,0,0,0,0]]'
```

The first needs 18 positions. The second is infeasible even at full grants. Its capacity is 1,090.

## Check the mathematics and the archived data

```sh
python3 -B verify.py
```

Keep assertions enabled. The [sequential game](verify_math.py) enumerates every grant size, slot choice, exit identity and possible progress value on small instances. The test compares 106,830 single-profile instances and 3,375 two-profile instances. On feasible instances a separate recursion checks arbitrary placements on the selected fixed grants. Another 57,960 cases compare the inverse expression with search over the forward planner.

The replay checks range boundaries, process exits, successful read counts and expected payload volumes in the CSV. It cannot independently confirm historical encryption operations.

## Repeat the live fixture

Use a local filesystem supporting SQLite WAL and Python with the PyCA cryptography package. [Versions](data/versions.json) records the environment used for the experiment. Each run requires a new destination directory.

```sh
tmp=$(mktemp -d)
python3 -B lab.py "$tmp/run"
python3 -B verify.py "$tmp/run"
cmp data/observations.csv "$tmp/run/observations.csv"
```

The [experiment](lab.py) runs [five plans with five exit placements](scenarios.py). Each trial uses a new disposable SQLite database and a fresh AES-256-GCM key. The worker commits its entire interval before encrypting. Each invocation within that trial uses a distinct index encoded as the suffix of a 96-bit nonce. Controlled exits use status 73 and explicitly skip normal cleanup after the committed update. The parent checks the database on every reopen. All 12 slots run even if the target has already been met.

A campaign includes 300 worker processes, 90 controlled exits and 31,496 successful authenticated round trips. We repeated the campaign with fresh random material and obtained identical nonsecret observations. Only the first campaign is saved and tabulated. In the shifted placement a fixed 128-position policy completes 1,056 operations. Moving the same five interruptions to the largest grants leaves 850. This is a consequence of the prescribed workload.

## Limits

This is a synthetic process-restart study. A live application must have exclusive ownership of each granted interval, reliable persistent state, clear completion semantics and independently enforced key-usage limits. A lost or untrusted allocator state requires the authorized recovery procedure. The example does not handle power failure, snapshot rollback, concurrent writers, high-availability failover or production key management. It does not estimate real interruption rates, measure encryption strength or authorize extending a key lifetime.

Rebuild the manuscript with `tectonic main.tex` after the offline checks.
