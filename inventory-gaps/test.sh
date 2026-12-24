#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B check_drawdown.py
python3 -B check_sampling.py
python3 -B check_compressed.py
python3 -B check_release.py
if [ "$#" -gt 0 ]; then
    python3 -B replay_compare.py "$1"
fi
