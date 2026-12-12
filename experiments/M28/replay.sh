#!/bin/sh
set -eu
d=experiments/M28
tmp=$(mktemp -d)
py=${PYTHON:-python3}
"$py" "$d/fire.py" "$tmp"
"$py" "$d/listen.py" "$tmp"
"$py" "$d/fire.py" "$tmp" answer
"$py" "$d/listen.py" "$tmp" choose
"$py" "$d/graft.py" "$tmp"
"$py" "$d/fire.py" "$tmp" relay
"$py" "$d/graft.py" "$tmp" choose
"$py" "$d/readback.py" "$tmp"
"$py" "$d/ring.py" "$tmp"
for file in fates ask reply rule latent echoes graft readback ring; do
    cmp "$tmp/$file.json" "$d/$file.json"
done
