#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -B run.py "$out"
for file in worlds.json 7425.bin 189.bin 945.bin free.bin distinct.bin
do
    cmp "$out/$file" "$file"
done
