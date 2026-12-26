#!/bin/sh
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
python3 -B -c 'if not __debug__: raise SystemExit("Enable assertions")'
python3 -B validation/exhaustive.py .
python3 -B validation/unknown_test.py .
python3 -B validation/repair_family.py
python3 -B validation/check_certificates.py
if [ "$#" -gt 0 ]; then
    python3 -B validation/certificates.py "$1" plans.json
    python3 -B validation/check_repairs.py "$1" plans.json additions.json
    python3 -B validation/optimize_independent.py "$1" plans.json
    python3 -B validation/unknown_field.py "$1" plans.json additions.json
    python3 -B validation/phases.py "$1" plans.json | cmp - phases.json
    python3 -B replay.py "$1" | cmp - plans.json
    python3 -B repair.py "$1" | cmp - additions.json
fi
