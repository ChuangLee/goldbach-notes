#!/bin/sh
set -eu
d=experiments/M33
tmp=$(mktemp -d)
py=${PYTHON:-python3}
"$py" "$d/exchange.py" build "$tmp"
"$py" "$d/carrier.py" "$tmp"
"$py" "$d/inherit.py" "$tmp"
for file in exchange.json align.bin carrier.json carrier.bin deck.bin second.json lineage.json blind.bin; do
    cmp "$tmp/$file" "$d/$file"
done
