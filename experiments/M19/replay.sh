#!/bin/sh
set -eu
py=${PYTHON:-python3}
d=experiments/M19
tmp=$(mktemp -d)
echo "$tmp"
"$py" "$d/write.py" "$tmp/twins.json"
cmp "$d/twins.json" "$tmp/twins.json"
if [ "${1:-}" = grow ]; then
  "$py" "$d/probe.py" "$tmp/twins.json" grow > "$tmp/readout.json"
  cmp "$d/readout.json" "$tmp/readout.json"
else
  "$py" "$d/probe.py" "$tmp/twins.json" '-..+.' '--.+.' '-.-+.'
fi
