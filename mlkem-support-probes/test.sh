#!/bin/sh
set -eu
cd "$(dirname "$0")"
work="$(mktemp -d .test-XXXXXX)"
trap 'rm -rf "$work"' EXIT HUP INT TERM
root="$(pwd)"
(cd "$work" && python3 -B "$root/mathematical/test_probes.py" > probes.log)
cmp mathematical/results.json "$work/results.json"
sh reproduce.sh
printf '%s\n' 'PASS: shared probe math and extracted OpenSSL source arithmetic'
