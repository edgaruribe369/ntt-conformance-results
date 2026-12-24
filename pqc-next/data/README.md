# Public historical issuance counts

The file source.tsv is the unmodified public historical
[cert-daily-stats.tsv](https://github.com/letsencrypt/website/blob/4f3700e8b4048fedaa8b82fd502b943240022f3b/static/js/cert-daily-stats.tsv)
from Let's Encrypt (Internet Security Research Group), pinned at commit
4f3700e8b4048fedaa8b82fd502b943240022f3b. Repository license text is preserved
in LICENSE.txt (MPL 2.0). The imported file and external material are not
covered by the original-code MIT license.

SHA-256: e249f60b576e1bd928a46f6786dd145315286a7d8919c1ad9994f71527324044
Git blob: 03ea9b24c301ae0c71521b900b1b1e537abcb79a

The study reads date and certs_issued only, deduplicates identical dates with
identical counts (fails on conflicting counts), and keeps the final 112
consecutive unique dates (2018-07-30 to 2018-11-18).
No private logs, individual subscriber data or live requests are used.
Historical TLS issuance counts are not MTC issuance observations. Uniform
two-hour subdivision, integer scale factors, certificate lifetimes, landmark
allocation, costs, and future scenarios are modeled. The modern scale is
motivated by the official January 2025 article reporting more than 340,000
certificates per hour at that time, and the January 2026 and October 2026
announcements on 160-hour and proposed 64-day lifetimes.
