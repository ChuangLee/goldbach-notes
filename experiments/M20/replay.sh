#!/bin/sh
set -eu
py=${PYTHON:-python3}
d=experiments/M20
tmp=$(mktemp -d)
echo "$tmp"
for src in tape seed; do
  "$py" "$d/echo.py" "$d/$src.json" > "$tmp/$src-run.json"
  cmp "$d/orbit.json" "$tmp/$src-run.json"
done
cat "$tmp/seed-run.json"
if [ "${1:-}" = grow ]; then
  "$py" "$d/grow.py" "$tmp"
  for name in tape seed orbit readout; do
    cmp "$d/$name.json" "$tmp/$name.json"
  done
fi
