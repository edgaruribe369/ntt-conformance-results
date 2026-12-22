# Compare local next-token predictions

Edgar Uribe · MIT · Python 3.12 standard library

Run directly with Python 3.12 from this directory. The portable archive contains the same source, tests and MIT license. No dependencies, network access or model downloads are needed.

~~~sh
python3 -I prediction-gate.zip --demo
python3 -B build.py
python3 -B -m unittest -v
~~~

The demo agrees on 4,056 of 4,096 positions. At 99% this just meets the threshold. One additional disagreement falls below it.

## Check a local pair

Generate two trusted UTF-8 JSONL exports from identical teacher-forced contexts. Use one record per scored position with exactly these five fields.

~~~json
{"example_id":"case-0001","position":0,"top1_token_id":73,"evaluation_id":"heldout-v1","tokenizer_id":"tokens-v3"}
~~~

Sort both files by example ID in ascending Unicode string order, then by numeric position. Use distinct files, unique keys, printable nonempty IDs up to 256 characters, nonnegative integers below 2⁶³ and lines up to 64 KiB. Pin the IDs and expected number of scored positions from your evaluation plan.

For a release decision, generate an independent roster from the evaluation plan before collecting predictions. Use the same ordering and remove the top1_token_id field. One roster line looks like this.

~~~json
{"example_id":"case-0001","position":0,"evaluation_id":"heldout-v1","tokenizer_id":"tokens-v3"}
~~~

~~~sh
python3 -I prediction-gate.zip --roster roster.jsonl --reference ref.jsonl --candidate candidate.jsonl \
  --evaluation-id heldout-v1 --tokenizer-id tokens-v3 --expected-rows 16384
~~~

The tool streams paired rows. Unequal keys, missing rows, duplicates, reordered rows, unexpected IDs or a count mismatch invalidate the run. It prints aggregate JSON only. The defaults are `--minimum-ppm 990000` and `--minimum-trials 4096`. Required matches are rounded up using integers.

| Exit | Decision | Meaning |
| ---: | --- | --- |
| 0 | MEETS | Enough observations and matches |
| 1 | BELOW | Enough observations, too few matches |
| 2 | INVALID | Check inputs, options, order and alignment |
| 3 | INSUFFICIENT | Too few observations for a decision |

**Trust limits.** The consumer must establish model identity, tokenizer version, input contexts and evaluation membership independently. Without the optional roster, identical omissions replaced by other rows in both files can preserve the count. A trusted roster catches substituted keys. It cannot detect a changed prompt under a reused key. Export labels alone cannot authenticate the predictions. Agreement measures fidelity to the reference at the scored positions. It gives no guarantee of correctness, downstream quality or behavior on new inputs. Keep local prediction logs out of source control.

## Run a pilot on a local model

1. Freeze the reference, candidate and tokenizer revisions. Freeze the template, context length, masking policy, tie rule, runtime and evaluation roster. Reserve complete prompts that were excluded from quantizer calibration.
2. Run each model on identical input tokens with sampling disabled. Use the argmax of the logits at index t−1 for the true input token at index t. Exclude padding, masked positions and the first token without a prediction. Use the same context boundaries for both models.
3. Write the two sorted JSONL files locally. Omit prompt text and avoid identifying case labels. Treat token IDs as sensitive. Use restricted temporary storage and dispose of logs according to policy.
4. Run the command above with the actual planned row count. Require exit code 0, demo false and roster_checked true for this check. Keep any other result out of automatic promotion. Record model and roster digests independently with the aggregate result.
5. In a shadow pilot, compare those results with domain-specific evaluations, prompt-level regressions and deployment latency. Set the real tolerances before evaluating new models. The illustrated 99% is a study setting.

The archive can be unpacked to inspect source and run tests. The build script regenerates it from six specified files, excludes model and log data and prints its SHA-256. Verify the digest against a trusted revision before running. A checksum from the same untrusted location cannot authenticate a download.
