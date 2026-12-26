#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
python3 -c 'import sys; sys.exit(0 if __debug__ else "Enable Python checks first")'
python3 study.py > results.json
sha256sum -c REPLAY.sha256
python3 brute.py
python3 close.py .
python3 check_rounding.py
python3 verify_calendars.py .
