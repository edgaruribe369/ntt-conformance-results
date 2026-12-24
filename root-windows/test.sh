#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B check.py
python3 -B verification.py
python3 -B ordered_dominance.py
python3 -B check_uniform.py
python3 -B study.py | cmp - study.json
