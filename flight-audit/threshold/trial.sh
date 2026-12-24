#!/bin/bash
# SPDX-License-Identifier: MIT
# Invoke via check.py, which provides a disposable working directory.
set -eu
test "$PWD" = "${QLOGDIR:-}" && test ! -e cert.pem && test ! -e key.pem && test ! -e measure || exit 2
export TMPDIR="$PWD"
cc measure.c -O2 -Wall -Wextra -lssl -lcrypto -o measure
umask 077
trap 'rm -f cert.pem key.pem' EXIT
openssl req -x509 -newkey ed25519 -days 1 -nodes -keyout key.pem -out cert.pem -subj '/CN=*.example.test' -addext 'subjectAltName=DNS:*.example.test'
for g in '*X25519MLKEM768:*SecP256r1MLKEM768:*SecP384r1MLKEM1024' '*SecP384r1MLKEM1024:*P-521:*P-384:*X25519'; do
    for i in $(seq 1 63); do
        host=$(printf "%0*d.example.test" "$i" 0)
        printf '%s %d ' "$g" "${#host}"
        ./measure cert.pem key.pem "$g" "$host"
    done
done
