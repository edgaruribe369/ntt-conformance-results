# Separately labeled release reports

Edgar Uribe · Synthetic evaluation fixtures

[The 24 synthetic reports](cases.json) each describe one example for run `demo-1`. The labels were assigned using the written policy before comparing any predictions. The evaluator should receive only the events. Compare each verdict to the expected label afterward. Preserve repeated rows and use attempt numbers to interpret events that arrive out of order.

The left shard requires alpha and beta. The right shard requires gamma and delta. Each case needs one first attempt. A first-attempt pass completes the case. Only gamma on the right may instead record a first-attempt skip. A first-attempt failure requires exactly one passing second attempt for the same run, shard and case. All other rows are disallowed.

- **CLEAN** means all four cases meet the policy without a retry.
- **RECOVERED** means every case meets the policy and one or more needed a retry.
- **BLOCK** means at least one requirement was missed or an extra event occurred.

The set tests specific decisions and ordering assumptions. Some reports deliberately share events in different orders. Report raw counts by label and review disagreements individually. The examples do not estimate the frequency of events in production.
