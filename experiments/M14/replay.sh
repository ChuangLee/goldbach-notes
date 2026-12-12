#!/bin/sh
# Default: play both directions from the frozen words. "all" rebuilds the parents.
set -eu
py=${PYTHON:-python3}
d=experiments/M14
w=$(mktemp -d)
echo "$w"
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
if [ "${1:-}" = all ]
then
  mkdir "$w/sol"
  export FOLD_LIB="$w/project.so" TREE_LIB="$w/tree.so"
  /usr/bin/clang++ -std=c++17 -O3 -shared -fPIC "$d/project.cpp" -o "$FOLD_LIB"
  /usr/bin/clang++ -std=c++17 -O3 -shared -fPIC "$d/tree.cpp" -o "$TREE_LIB"
  axis() {
    "$py" "$d/axis.py" "$2" "$3" "$4" "$w/sol" > "$w/$1.jsonl"
  }
  axis test4 4096 1,2,4,8,16,32,64,128 A1,A2,G1
  axis test16 16384 128,16,4,8,1,2,32,64 A1,A2,G1
  axis test65 65536 128,64,32,16 G1,A2,A1
  "$py" "$d/axis.py" 65536 8 G1,A2 "$w/sol" >> "$w/test65.jsonl"
  axis k8b 65536 8 A1
  axis small65 65536 4,2,1 G1,A2,A1
  axis extend65 65536 256 G1
  axis sq65 65536 256 A2
  "$py" "$d/local.py" "$w/sol" > "$w/local.jsonl"
  "$py" "$d/combine.py" "$w"
  for n in 4096 16384 65536
  do
    "$py" "$d/tree.py" "$n" A2 A1 G1 > "$w/tree$n.jsonl"
  done
  "$py" "$d/gate.py" 4096 16384 65536 > "$w/leaf.jsonl"
  for c in 2 4
  do
    "$py" "$d/search.py" "$w/sol" "$c" 120 > "$w/evo$c.jsonl"
  done
  "$py" "$d/transfer.py" "$w" 16384 2 16,18,20,22,24,26,28 3000 -1 full,flat,cold,perm > "$w/mid2.jsonl"
  "$py" "$d/transfer.py" "$w" 16384 4 60,64,68,72,76,80,84 3000 -1 full,flat,cold,perm > "$w/mid4.jsonl"
  "$py" "$d/transfer.py" "$w" 65536 2 16,20,24 2300 -1 full > "$w/large2.jsonl"
  "$py" "$d/transfer.py" "$w" 65536 4 96,112,128,80 1800 -1 full > "$w/large4.jsonl"
  "$py" "$d/seed.py" "$w" 4096 32,40,42,44,48 1800 .4 .85 4 > "$w/seam4.jsonl"
  "$py" "$d/seed.py" "$w" 16384 64,72,76,80 1200 .4 .85 4 > "$w/seam16.jsonl"
  "$py" "$d/seed.py" "$w" 65536 96,112,128 1050 .4 .85 4 > "$w/seam65.jsonl"
  "$py" "$d/grun.py" "$w" 4096 2,37 2,32 2,24 4,64 4,80 4,96 > "$w/g4.jsonl"
  "$py" "$d/grun.py" "$w" 16384 2,53 2,48 2,32 4,128 4,160 4,200 > "$w/g16.jsonl"
  "$py" "$d/grun.py" "$w" 65536 2,111 2,96 2,64 4,256 4,400 4,512 > "$w/g65.jsonl"
  "$py" "$d/pack.py" "$w"
fi
"$py" "$d/pack.py"
"$py" "$d/orbit.py" > "$w/orbit.jsonl"
"$py" "$d/reverse.py" > "$w/reverse.jsonl"
cmp "$w/orbit.jsonl" "$d/orbit.jsonl"
cmp "$w/reverse.jsonl" "$d/reverse.jsonl"
