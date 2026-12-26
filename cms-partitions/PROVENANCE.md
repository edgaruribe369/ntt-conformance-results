# Recipient counts

These two distributions describe distinct other participants in historical internal email. All payload sizes, key choices, packaging, transport costs and permission to share recipient identifiers are external assumptions. Neither dataset records encrypted envelopes, hidden-copy policy or modern deployment traffic. Only aggregate frequencies for positive group sizes are included. No message text, recipient identities, labels or individual event times are distributed. Source materials remain subject to their upstream terms.

## Enron core

The [Cornell dataset description](https://www.cs.cornell.edu/~arb/data/email-Enron/) distinguishes the full release from a version capped at 25 participants. The pinned source is the [numeric size vector](https://github.com/hypernetwork-research-group/motif_representation_learning/blob/40dfe456055faca6d097fc8614c701163b6c254c/datasets/__datasets__/email-Enron-full/email-Enron-full-nverts.txt) of the full release mirrored by the Hypernetwork Research Group. Its [README](https://github.com/hypernetwork-research-group/motif_representation_learning/blob/40dfe456055faca6d097fc8614c701163b6c254c/datasets/__datasets__/email-Enron-full/README.txt) describes core senders and recipients. No other data file is needed.

Each of 10,885 lines counts a distinct participant set's size for one event, including its sender. Repeated events are retained. Subtract one to count other core participants. Exclude 431 singleton sets, which provide no other core recipient. There are 10,454 positive groups, including 2,514 with at least two recipients and 16,029 total modeled deliveries. The maximum is 36. The two groups larger than 24 recipients account for the difference from the 10,883 events reported for the capped release before singleton filtering. External recipients and the distinction between recipient types cannot be recovered.

Credit Austin R. Benson, Rediet Abebe, Michael T. Schaub, Ali Jadbabaie and Jon Kleinberg, [Simplicial closure and higher-order link prediction](https://doi.org/10.1073/pnas.1800683115), PNAS 115(48), E11221–E11230 (2018).

## European research institution

[Stanford SNAP email-Eu-core-temporal](https://snap.stanford.edu/data/email-Eu-core-temporal.html) describes anonymized internal sender, receiver and second triples. The pinned [numeric mirror](https://github.com/itavares/Temporal-Link-Prediction-and-Community-Detection/blob/53ba859599905f4a0ae8e8e8e0b20239bb03df12/email-Eu-core-temporal.txt) agrees on 986 nodes and 332,334 temporal edges. It shares Git blob 6d864f3a7d511359c8fc19c6a83b4e2302741669 with a [second mirror](https://github.com/rajsanghavi007/Network-Analysis-and-Community-Detection-in-Corporate-Email-Networks-/blob/490581fa42028198665cceac2c4b7a30310bc177/email-Eu-core-temporal.txt).

For each sender and exact timestamp, count distinct receivers other than the sender. There were no self edges. Collapsing repeated triples removes 4,998 rows. This yields 209,508 proxy groups, of which 36,220 have at least two receivers. There are 327,336 modeled deliveries. The maximum group size is 39. Independent messages within a second may be merged and one message spanning seconds may be split. These are reconstructed groups, not observed message boundaries.

Credit Ashwin Paranjape, Austin R. Benson and Jure Leskovec, [Motifs in Temporal Networks](https://doi.org/10.1145/3018661.3018731), WSDM, 601–610 (2017).

## Offline reproduction

Obtain only the linked raw numeric files. Preserve the original bytes and line endings. In the directory containing the script and histograms, supply paths to local copies.

```sh
python3 extract.py enron /path/to/email-Enron-full-nverts.txt --check inputs/enron.csv
python3 extract.py eu /path/to/email-Eu-core-temporal.txt --check inputs/eu.csv
```

Omit the check option to print the generated CSV. The script uses the Python standard library and checks each SHA-256 before parsing.

```text
9f579d7c1c4a3f5db33e663525f2c271d794799a8900b3cd79f7f00d29b046f7  email-Enron-full-nverts.txt
1835c94dc6685dcf2a614a1b6a0275b323dd4002f7aa111fbe9f76db8864391f  email-Eu-core-temporal.txt
```
