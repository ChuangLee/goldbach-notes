#!/bin/sh
set -eu
d=experiments/M31
tmp=$(mktemp -d)
py=${PYTHON:-python3}
"$py" "$d/forge.py" "$tmp"
"$py" "$d/breed.py" "$tmp"
"$py" "$d/play.py" "$tmp"
for file in board.json frame.json light.bin wheel.json; do
    cmp "$tmp/$file" "$d/$file"
done
