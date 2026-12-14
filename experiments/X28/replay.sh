#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
"$py" -B ../../x/kg/test_price.py -q
"$py" -B check.py
for file in limits parity chain team; do
    "$py" -B "$file.py" | diff -u "$file.json" -
done
"$py" -B cases.py
"$py" -B ../../x/kg price @X28-cover-bound --check > /dev/null
"$py" -B ../../x/kg/reuse.py --audit-all X28-
