#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -B run.py "$out"
cmp "$out/joint.json" joint.json
cmp "$out/run.json" run.json
python3 -B joint.py
