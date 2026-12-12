#!/bin/sh
set -eu
py=${PYTHON:-python3}
d=experiments/M24
tmp=$(mktemp -d)
echo "$tmp"
if [ "${1:-}" = grow ]; then
  export FUSE="$tmp/fuse.so"
  c++ -std=c++17 -O3 -fPIC -shared experiments/M15/fuse.cpp -o "$FUSE"
  "$py" "$d/blind.py" "$tmp"
  "$py" "$d/cut.py" "$tmp"
  "$py" "$d/loop.py" "$tmp" "$tmp"
  for f in pulse563 pulse1899 relay bits mutants; do
    cmp "$tmp/$f.json" "$d/$f.json"
  done
  src=$tmp
else
  if [ "${1:-}" = loop ]; then
    "$py" "$d/loop.py" "$d/bits.json" mutate "$tmp"
    cmp "$tmp/mutants.json" "$d/mutants.json"
  fi
  src=$d
fi
"$py" "$d/read.py" "$src" "$tmp/readout.json"
cmp "$d/readout.json" "$tmp/readout.json"
