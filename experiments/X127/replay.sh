#!/bin/sh
# [B] Temporary copies keep A's sources and all previous samples intact.
# Run in the repository root on the Mac, e.g. PYTHON=python3 sh experiments/X127/replay.sh
set -eu
py=${PYTHON:-python3}
work=$(mktemp -d)
dest=experiments/X127
# Only coefficient 0 aliases with 2X. R41 reads indices X/2 through X.
sed -e 's/for e in (14, 16, 18, 20, 22, 23)/for e in (20, 23, 25, 27)/' \
    -e 's/n = 2 \* X + 2/n = 2 * X/' experiments/R41/scale.py > "$work/scale.py"
"$py" "$work/scale.py"
cp "$work/scale.json" experiments/R41/scale-big.json
cp experiments/R46/ledger.py "$work/ledger.py"
NS=256000000,1024000000 "$py" "$work/ledger.py"
cp "$work/ledger-big.json" "$dest/ledger-cut.json"
# Same computation with the entire support of Omega(m).
sed 's/range(0, 7)/range(int(om[big].max()) + 1)/g' experiments/R46/ledger.py > "$work/ledger.py"
NS=1000000,4000000,16000000,64000000,9699690,256000000,1024000000 "$py" "$work/ledger.py"
cp "$work/ledger-big.json" "$dest/ledger-full.json"
cp experiments/R46/farey.py "$work/farey.py"
NS=2048,8192 TS=1.0 "$py" "$work/farey.py"
cp "$work/farey-big.json" "$dest/farey.json"
"$py" "$dest/audit.py"
