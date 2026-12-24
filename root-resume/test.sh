#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B independent_check.py
python3 -B compare_implementation.py
python3 -B check_single.py
python3 -B check_interleavings.py
python3 -B study.py | cmp - results.json
python3 -B http_replay.py --smoke
