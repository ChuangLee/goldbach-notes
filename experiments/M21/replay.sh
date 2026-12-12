#!/bin/sh
set -eu
py=${PYTHON:-python3}
d=experiments/M21
tmp=$(mktemp -d)
echo "$tmp"
for n in 563 1899; do
  "$py" "$d/splice.py" "$d/tiles.json" "$d/tape$n.json" > "$tmp/pairs$n.json"
  cmp "$d/pairs$n.json" "$tmp/pairs$n.json"
done
if [ "${1:-}" = grow ]; then
  "$py" "$d/learn.py" "$tmp/tiles.json"
  "$py" "$d/braid.py" "$tmp"
  export FUSE="$tmp/fuse.so"
  c++ -std=c++17 -O3 -fPIC -shared experiments/M15/fuse.cpp -o "$FUSE"
  "$py" "$d/rejoin.py" "$tmp"
  for name in tiles unit mix tape563 tape1899 pairs563 pairs1899 plane; do
    cmp "$d/$name.json" "$tmp/$name.json"
  done
fi
