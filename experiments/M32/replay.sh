#!/bin/sh
set -eu
d=experiments/M32
tmp=$(mktemp -d)
py=${PYTHON:-python3}
"$py" "$d/thread.py" "$tmp"
"$py" "$d/fold.py" "$tmp"
for file in time.bin thread.json clock.json rewrite.json; do
    cmp "$tmp/$file" "$d/$file"
done
"$py" "$d/loom.py"
