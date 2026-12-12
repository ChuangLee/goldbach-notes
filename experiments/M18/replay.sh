#!/bin/sh
# Run at the repository root. Python 3.10+, standard library.
set -eu
d=experiments/M18
py=${PYTHON:-python3}
tmp=$(mktemp -d)
echo "$tmp"
if [ "${1:-}" = grow ]
then
  "$py" "$d/dual.py" "$tmp/loom.json"
  cmp "$tmp/loom.json" "$d/loom.json"
  "$py" "$d/front.py" "$tmp/front.json"
  cmp "$tmp/front.json" "$d/front.json"
  "$py" "$d/splice.py" "$tmp/splice.json"
  cmp "$tmp/splice.json" "$d/splice.json"
fi
"$py" "$d/read.py" "$d/loom.json" > "$tmp/trace.json"
cmp "$tmp/trace.json" "$d/trace.json"
"$py" "$d/meet.py" "$d/loom.json" "$tmp/trace.json" "$d/front.json"
