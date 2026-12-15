#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
cp check_cut.py "$w/"
python3 -B "$w/check_cut.py" > "$w/out"
cmp "$w/out" check_cut.json
echo "ok check_cut.json"
cp replay.py "$w/"
python3 -B "$w/replay.py" > "$w/out"
cmp "$w/out" replay.json
echo "ok replay.json"
