#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B -c "if not __debug__: raise SystemExit(2)"
python3 -B study.py | cmp - examples.json
python3 -B validation/measured_anomaly.py
python3 -B validation/check_shared.py
python3 -B validation/test_three_lanes.py
python3 -B validation/jump.py
python3 -B validation/joint_audit.py .
if [ "$#" -gt 0 ]; then
    python3 -B validation/check_reserved.py . --archive "$1"
    python3 -B validation/baseline.py "$1" | cmp - headroom-inputs.json
    python3 -B validation/dynamic.py "$1"
    python3 -B validation/check_joint.py "$1"
    python3 -B validation/field_joint.py "$1" joint.json
    python3 -B joint.py "$1" | cmp - joint.json
    python3 -B validation/headroom.py "$1" | cmp - headroom-results.json
else
    python3 -B validation/check_reserved.py .
fi
if [ "${REMEASURE:-0}" = 1 ]; then
    scratch="$(mktemp -d ./flight-recheck.XXXXXX)"
    trap 'rm -rf "$scratch"' EXIT HUP INT TERM
    cc -O2 -Wall -Wextra -Werror -I fixture measure_flights.c -lssl -lcrypto -o "$scratch/measure"
    "$scratch/measure" | cmp - flights.csv
fi
