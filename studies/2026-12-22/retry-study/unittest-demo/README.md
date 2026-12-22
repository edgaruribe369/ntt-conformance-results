# Four final passes, two different histories

Edgar Uribe

A dashboard that keeps only the last outcome for each test shows four passes in both runs. Only the attempt records show that a required check failed once. That distinction matters when a team requires review after a retry.

| Scenario | Distinct tests | Attempts | Failed attempts | Final passes |
| --- | ---: | ---: | ---: | ---: |
| Clean input | 4 | 4 | 0 | 4 |
| Changed input on retry | 4 | 5 | 1 | 4 |

## Reproduce

Run from this directory with Python 3.10 or later. The script uses the standard library. The middle command uses the optional shell utility `cmp` to compare output with [events.jsonl](events.jsonl).

~~~sh
python3 -B run_demo.py
python3 -B run_demo.py | cmp - events.jsonl
python3 -B run_demo.py --clean
~~~

Each invocation exercises both scenarios and validates the histories before printing one. The default prints the retry scenario. The last command prints the clean control. These alternate fixtures deliberately share the run label `demo-1` to keep the comparison fixed. Evaluate them separately.

## What happened

[run_demo.py](run_demo.py) runs two logical shards sequentially in one process. The left shard runs `test_trim` and `test_join`. The right runs `test_casefold` and `test_label`. Python's `unittest.TextTestRunner` generates success and failure callbacks. The script retries only failed methods, once, in their original shard. It stops on unexpected errors or missing callbacks.

The label test expects the uppercased input to equal `READY`. The controlled first input is `draft`, and the retry input is `ready`. The clean control supplies `ready` on its first attempt. This deliberate input change creates a reproducible failure. It provides no evidence of spontaneous flakiness or a bug in a runner.

A release rule that requires first-attempt success must distinguish these histories. Any rule receiving only the map from shard and test name to final outcome sees identical input for both. Keep attempt numbers and outcomes when that distinction matters. A report alone cannot prove the tests ran.
