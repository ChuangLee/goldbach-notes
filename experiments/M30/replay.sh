#!/bin/sh
set -eu
d=experiments/M30
tmp=$(mktemp -d)
py=${PYTHON:-python3}
"$py" "$d/grow.py" "$tmp"
"$py" "$d/run.py" "$tmp"
for file in dial.json run.json; do
    cmp "$tmp/$file" "$d/$file"
done
