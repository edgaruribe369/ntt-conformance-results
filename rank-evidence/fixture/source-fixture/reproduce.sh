#!/bin/sh
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d ./local-build.XXXXXXXX)
trap 'rm -rf "$work"' EXIT INT TERM
cc -std=c11 -O0 -Wall -Wextra -Wpedantic -Werror -shared -fPIC harness.c -o "$work/O0.so"
cc -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror -shared -fPIC harness.c -o "$work/O2.so"
cc -std=c11 -O2 -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra -Wpedantic -Werror -shared -fPIC harness.c -o "$work/O2-ubsan.so"
python3 -B verify.py --build O0 "$work/O0.so" --build O2 "$work/O2.so" --build O2-ubsan "$work/O2-ubsan.so" > "$work/results.json"
if [ "${1:-}" = "--generate" ]; then
  cat "$work/results.json"
else
  cmp results.json "$work/results.json"
  echo 'PASS: all source-level arithmetic controls reproduced bit-for-bit.'
fi
