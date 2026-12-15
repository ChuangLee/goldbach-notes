#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
cp twins.py "$w/"
python3 -B "$w/twins.py" > "$w/out"
cmp "$w/out" twins.json
echo "ok twins.json"
cp code_replay.py "$w/"
python3 -B "$w/code_replay.py" > "$w/out"
cmp "$w/out" code_replay.json
echo "ok code_replay.json"
cp code_replay.json "$w/"
cp and_replay.py "$w/"
python3 -B "$w/and_replay.py" > "$w/out"
cmp "$w/out" and_replay.json
echo "ok and_replay.json"
cp posterior_replay.py "$w/"
python3 -B "$w/posterior_replay.py" > "$w/out"
cmp "$w/out" posterior_replay.json
echo "ok posterior_replay.json"
cp sampling_replay.py "$w/"
python3 -B "$w/sampling_replay.py" > "$w/out"
cmp "$w/out" sampling_replay.json
echo "ok sampling_replay.json"
