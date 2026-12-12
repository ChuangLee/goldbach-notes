#!/bin/sh
set -eu
d=experiments/M27
tmp=$(mktemp -d)
py=${PYTHON:-python3}
for name in loom forks scatter; do
    "$py" "$d/$name.py" "$tmp"
    cmp "$tmp/$name.json" "$d/$name.json"
done
