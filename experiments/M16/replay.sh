#!/bin/sh
# From the repository root. Pass "grow" to reconstruct both machine files.
set -eu
root=$PWD/experiments
dir=$root/M16
py=${PYTHON:-python3}
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [ "${1:-}" = grow ]
then
  tmp=$(mktemp -d)
  echo "$tmp"
  export FUSE="$tmp/fuse.so"
  c++ -std=c++17 -O3 -fPIC -shared "$root/M15/fuse.cpp" -o "$FUSE"
  cd "$tmp"
  "$py" "$dir/fork.py" "$root/M15/packet563.json" "$root/M15/packet1899.json"
  for n in 563 1899
  do
    cmp "fork$n.json" "$dir/fork$n.json"
  done
fi
"$py" "$dir/switch.py" "$dir/fork563.json" "$dir/fork1899.json"
