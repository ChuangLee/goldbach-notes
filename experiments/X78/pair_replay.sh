#!/bin/sh
set -eu
cd "$(dirname "$0")"
for prover in ../X75/gate_cert.py cov_cert.py alllength_cert.py
do
 python3 -B "$prover" --verify >/dev/null
 printf 'OK %s\n' "$prover"
done
