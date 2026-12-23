# Version and advisory review

Edgar Uribe · 22 December 2026 · [Signed TLS experiment](wire.py) · [Paper](TLS-Padding.pdf)

The TLS endpoint and signing library in this experiment use different OpenSSL builds. Inventory each separately. A list of fixes for one library cannot establish the status of another.

| Component | Observed here | Upstream record on 22 December |
| --- | --- | --- |
| TLS 1.3 via Python ssl | OpenSSL 3.5.10 | [Downloads](https://www.openssl-library.org/source/) listed 3.5.10 LTS, 4.0.4 and 4.1.1 on supported tracks. |
| Application signatures | cryptography 50.0.0 reporting OpenSSL 4.0.1 | The [stable Python changelog](https://cryptography.io/en/stable/changelog/) listed 51.0.1. Inspect the backend actually loaded in your environment. |
| TLS record structure | One application record per write in this fixture | [RFC 9846](https://www.rfc-editor.org/rfc/rfc9846.html) supersedes RFC 8446. Sections 5.2 and 5.4 describe record protection and optional inner padding. Our zeros are part of the application frame. |

The [OpenSSL timeline](https://www.openssl-library.org/news/timeline/index.html) lists three low-severity advisories for 22 December. The table covers the 3.5, 4.0 and 4.1 lines only. Version boundaries below are from the vendor series records, independent of whether a particular package is available or contains a backport.

| Advisory | Vendor version boundaries | Relevance to the fixture |
| --- | --- | --- |
| [CVE-2026-95690](https://www.openssl-library.org/news/vulnerabilities-3.5/) | Before 3.5.11, 4.0.5 and 4.1.2 on those lines | DTLS handshake reassembly. This fixture uses stream TLS. |
| [CVE-2026-120664](https://www.openssl-library.org/news/vulnerabilities-4.0/) | Before 3.5.11, 4.0.5 and 4.1.2 on those lines | RFC 3779 certificate path processing. The generated local certificate has no IP address blocks extension. Certificate and hostname verification remain enabled. |
| [CVE-2026-121481](https://www.openssl-library.org/news/vulnerabilities-4.1/) | Before 4.0.5 and 4.1.2 on those lines | The vendor identifies a very large input condition in an encoding function. The test uses small buffers. The 4.0 backend falls inside a listed version range. |

This is a dated scope review of published issues. It does not establish exploitability, patch status or safety for any system. The padding method does not fix any CVE. The test uses only valid synthetic data on a local in-memory connection. For current deployments consult upstream and distribution-specific notices for the exact builds and configurations in use.
