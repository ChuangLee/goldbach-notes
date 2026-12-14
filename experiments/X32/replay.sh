#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
if ! "$py" -B -c 'import numpy' 2>/dev/null && [ -z "${PYTHON:-}" ] && [ -x "$HOME/miniforge3/envs/py312/bin/python3" ]; then
    py="$HOME/miniforge3/envs/py312/bin/python3"
fi
"$py" -B -c 'import numpy,sys; assert sys.flags.optimize==0'
"$py" -B ../../x/kg/test_frontier.py
"$py" -B ../M65/minimal.py
for part in learn trial static holdout binary decisions team; do
    "$py" -B "$part.py"
done
"$py" -B ../../x/il/il.py judge X32
"$py" -B ../../x/kg frontier example.json --next
"$py" -B ../../x/kg/reuse.py --audit-all X32-
if [ "${1:-}" = "--timing" ]; then
    "$py" -B benchmark.py
fi
