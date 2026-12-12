#!/bin/sh
# Root of goldbach-notes. Default reads only the two anonymous packets.
set -eu
d=experiments/M15
w=$(mktemp -d)
echo "$w"
py=${PYTHON:-python3}
export FUSE="$w/fuse.so" VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
c++ -std=c++17 -O3 -fPIC -shared "$d/fuse.cpp" -o "$FUSE"
if [ "${1:-}" = all ]
then
  "$py" "$d/grow.py" 4096 16384 > "$w/birth.jsonl"
  cmp "$w/birth.jsonl" "$d/birth.jsonl"
  # Rebuild the two packet files and trigger.json from the original operations.
  "$py" "$d/packet.py"
fi
"$py" "$d/readout.py" "$d/packet563.json" "$d/packet1899.json" > "$w/blind.jsonl"
cmp "$w/blind.jsonl" "$d/blind.jsonl"
