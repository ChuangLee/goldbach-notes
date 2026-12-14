#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
"$py" -B test_x27.py
"$py" -B proof.py
"$py" -B cube.py --search | diff -u cube.json -
for file in trial lift response paired collision triples team; do
    "$py" -B "$file.py" | diff -u "$file.json" -
done
