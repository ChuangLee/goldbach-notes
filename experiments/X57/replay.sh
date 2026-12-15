#!/bin/sh
set -eu
cd "$(dirname "$0")"
p="${PYTHON:-python3}"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp ./*.py ./*.json "$work/"
for s in series certificate pd_cert addresses; do
    "$p" -B "$work/$s.py" >"$work/$s.json"
    cmp "$s.json" "$work/$s.json"
    echo "ok $s"
done
for s in verify beyond single; do
    "$p" -B "$work/$s.py" --verify > /dev/null
    echo "ok $s"
done
"$p" -B "$work/large.py" > /dev/null
cmp large.json "$work/large.json"
echo "ok large"
