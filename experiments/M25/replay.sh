#!/bin/sh
set -eu
d=experiments/M25
py=${PYTHON:-python3}
tmp=$(mktemp -d)
echo "$tmp"
"$py" "$d/weave.py" "$tmp"
"$py" "$d/jump.py" build "$tmp"
"$py" "$d/tap.py" "$tmp"
"$py" "$d/inverse.py" build "$tmp"
for name in machine worlds clock tap inverse; do
  cmp "$tmp/$name.json" "$d/$name.json"
done
if [ "${1:-}" = grow ]; then
  "$py" "$d/seats.py" "$tmp"
  cmp "$tmp/seats.json" "$d/seats.json"
fi
