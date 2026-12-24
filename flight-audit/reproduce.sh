#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
cd "$(dirname "$0")"
unset QLOGDIR SSLKEYLOGFILE PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
openssl version
python3 audit.py
python3 verify.py
python3 experiment.py | cmp - measured.csv
python3 threshold/check.py | cmp - threshold/reference.csv
echo "Both recorded tables match fresh runs."
