#!/bin/sh
set -eu
d=experiments/M29
tmp=$(mktemp -d)
py=${PYTHON:-python3}
"$py" "$d/plane.py" send "$tmp"
"$py" "$d/braid.py" "$tmp/pulse.bin" "$tmp/edges.json"
"$py" "$d/plane.py" read "$tmp"
"$py" "$d/switch.py" "$tmp"
"$py" "$d/splice.py" "$tmp"
for file in pulse.bin edges.json return.json switch.json splice.json; do
    cmp "$tmp/$file" "$d/$file"
done
