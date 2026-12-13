#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -B run.py "$out"
for name in old.bin new.bin odd.bin absent.bin trace.json
do
    cmp "$out/$name" "$name"
done
