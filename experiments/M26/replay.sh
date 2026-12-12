#!/bin/sh
set -eu
d=experiments/M26
tmp=$(mktemp -d)
"${PYTHON:-python3}" "$d/echo.py" "$tmp"
cmp "$tmp/echo.json" "$d/echo.json"
