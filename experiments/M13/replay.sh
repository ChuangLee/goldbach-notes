#!/bin/sh
# Run at repo root. Keep raw matrices and driver output outside the ledgers.
set -eu
d=experiments/M13
w=$(mktemp -d)
echo "$w"
py=${PYTHON:-python3}
/usr/bin/clang++ -std=c++17 -O3 -march=native -shared -fPIC experiments/M11/gram.cpp -o "$w/gram.so"
export M11_GRAM="$w/gram.so" VECLIB_MAXIMUM_THREADS=1
if [ "$(uname)" = Darwin ]
then
  /usr/bin/clang++ -std=c++17 -O3 -shared -fPIC -framework Accelerate experiments/M12/sparse.cpp -o "$w/acc.so"
  export M12_ACC="$w/acc.so"
fi
for e in 14 16 18
do
  n=$((1<<e))
  for c in 1 1.2
  do
    "$py" "$d/mutate.py" "$n" "$c" "$w/Y$e-$c.npz" > "$w/mut$e-$c.jsonl"
  done
  "$py" "$d/spectral.py" "$n" 0 > "$w/out${e}0.jsonl"
  "$py" "$d/spectral.py" "$n" .3 > "$w/out${e}1.jsonl"
done
for e in 18 20
do
  n=$((1<<e))
  for mode in rough ledger t5 c3
  do
    "$py" "$d/sparse5.py" "$n" "$mode" abcd > "$w/$e$mode.jsonl"
  done
  "$py" "$d/bisect5.py" "$n" abcd > "$w/fr$e.jsonl"
done
"$py" "$d/collect.py" "$w"
