#!/bin/sh
set -eu
cd "$(dirname "$0")"
for check in check_tri.py table.py true_table.py paint.py mahler.py cycle.py six_cert.py mixed.py leaves.py harmonic.py random_probe.py
do
 python3 -B "$check" --verify >/dev/null
 printf 'OK %s\n' "$check"
done
