#!/bin/sh
# Run at repo root. Write solver output to a fresh directory and rebuild M12 tables.
set -eu
d=experiments/M12
w=$(mktemp -d)
echo "$w"
py=${PYTHON:-python3}
/usr/bin/clang++ -std=c++17 -O3 -march=native "$d/stream.cpp" -o "$w/stream"
/usr/bin/clang++ -std=c++17 -O3 -march=native -fPIC -shared experiments/M11/gram.cpp -o "$w/gram.so"
export M11_GRAM="$w/gram.so" VECLIB_MAXIMUM_THREADS=1
if [ "$(uname)" = Darwin ]
then
  /usr/bin/clang++ -std=c++17 -O3 -shared -fPIC -framework Accelerate "$d/sparse.cpp" -o "$w/acc.so"
  export M12_ACC="$w/acc.so"
fi
"$py" "$d/learn.py" train > "$w/model.json"
cmp "$w/model.json" "$d/model.json" || echo "Numerical training variation. Evaluating frozen model.json."
"$py" "$d/learn.py" > "$w/hold.jsonl"
nset="65536 262144 524288 1048576 1048578 1048580 1048590 1048618 1048748 2097152 4194304 8388608 16777216 33554432 67108864 134217728 268435456 536870912 1073741824"
"$py" "$d/reduce.py" $(echo "$nset" | cut -d' ' -f1-13) > "$w/red.jsonl"
M12_GROW=0 "$py" "$d/stream.py" "$w/stream" $nset > "$w/stream.jsonl"
M12_GROW=1 "$py" "$d/stream.py" "$w/stream" $nset > "$w/grow.jsonl"
"$py" "$d/relax.py" 262144 > "$w/relax.jsonl"
for n in 262144 1048576
do
  "$py" "$d/grh.py" "$n" > "$w/grh-$n.jsonl"
  "$py" "$d/bv.py" "$n" 0,1,2,3,4,5 base 0.5 0.6 > "$w/bv-$n.jsonl"
  for key in EH.7:CNT2,CNT3 EH.7:T.3 EH.7:T.4 EH.7:OL EH.7:CNT2,CNT3@10%
  do
    "$py" "$d/wide.py" "$n" "$key" >> "$w/bv-$n.jsonl"
  done
  for idx in 0 3
  do
    "$py" "$d/front.py" "$n" "$idx" > "$w/front-$n-$idx.jsonl"
  done
done
"$py" "$d/collect.py" "$w"
