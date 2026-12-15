#!/bin/sh
set -eu
cd "$(dirname "$0")"
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
cp spectral.py "$w/"
python3 -B "$w/spectral.py" > "$w/out"
cmp "$w/out" spectral.json
echo "ok spectral.json"
cp residue_test.py "$w/"
python3 -B "$w/residue_test.py" > "$w/out"
cmp "$w/out" residue_test.json
echo "ok residue_test.json"
cp sift_test.py "$w/"
python3 -B "$w/sift_test.py" > "$w/out"
cmp "$w/out" sift_test.json
echo "ok sift_test.json"
