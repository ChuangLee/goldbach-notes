#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
cp quantum.py "$w/"
python3 -B "$w/quantum.py" > "$w/out"
cmp "$w/out" quantum.json
echo "ok quantum.json"
cp shared.py "$w/"
python3 -B "$w/shared.py" > "$w/out"
cmp "$w/out" shared.json
echo "ok shared.json"
cp thermal.py "$w/"
python3 -B "$w/thermal.py" > "$w/out"
cmp "$w/out" thermal.json
echo "ok thermal.json"
cp quantum_replay.py "$w/"
python3 -B "$w/quantum_replay.py" > "$w/out"
cmp "$w/out" quantum_replay.json
echo "ok quantum_replay.json"
cp dimension_replay.py "$w/"
python3 -B "$w/dimension_replay.py" > "$w/out"
cmp "$w/out" dimension_replay.json
echo "ok dimension_replay.json"
cp dimension_tight.py "$w/"
python3 -B "$w/dimension_tight.py" > "$w/out"
cmp "$w/out" dimension_tight.json
echo "ok dimension_tight.json"
cp higher_replay.py "$w/"
python3 -B "$w/higher_replay.py" > "$w/out"
cmp "$w/out" higher_replay.json
echo "ok higher_replay.json"
