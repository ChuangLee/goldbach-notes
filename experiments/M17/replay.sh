#!/bin/sh
# From the root. Only Python 3.10+ and the standard library.
set -eu
d=experiments/M17
py=${PYTHON:-python3}
if [ "${1:-}" = grow ]
then
  out=$(mktemp -d)
  echo "$out"
  "$py" "$d/grow.py" "$out"
  "$py" "$d/loop.py" "$out/gate1899.json" "$out/loop.json"
  "$py" "$d/jump.py" "$out/loop.json" "$out/jump.json"
  for file in gate563.json gate1899.json loop.json jump.json
  do
    cmp "$d/$file" "$out/$file"
  done
else
  "$py" "$d/loop.py" "$d/loop.json"
fi
