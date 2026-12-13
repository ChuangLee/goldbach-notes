#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -B run.py "$out"
for name in source.bin shift.bin off1.bin off2.bin off3.bin pulse.json
do
    cmp "$out/$name" "$name"
done
