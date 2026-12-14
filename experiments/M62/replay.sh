#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
if ! "$py" -B -c 'import numpy' 2>/dev/null && [ -z "${PYTHON:-}" ] && [ -x "$HOME/miniforge3/envs/py312/bin/python3" ]; then
    py="$HOME/miniforge3/envs/py312/bin/python3"
fi
"$py" -B ../../x/kg/test_weigh.py
"$py" -B test_m62.py
for file in theory scan audit refine cross summary team; do
    "$py" -B "$file.py" | diff -u "$file.json" -
done
