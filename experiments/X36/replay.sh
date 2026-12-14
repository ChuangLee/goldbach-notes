#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
if ! "$py" -B -c 'import numpy' 2>/dev/null && [ -z "${PYTHON:-}" ] && [ -x "$HOME/miniforge3/envs/py312/bin/python3" ]; then
    py="$HOME/miniforge3/envs/py312/bin/python3"
fi
"$py" -B -c 'import numpy,sys; assert sys.flags.optimize==0 and sys.version_info>=(3,10)'
export X36_CHECK=1
for phase in history_test pack_test roles empty cascade adjacent transfer layouts policies visits audit orders period envelope decide screen dispatch deploy weighted; do
    echo "X36 $phase"
    "$py" -B "$phase.py"
done
"$py" -B ../../x/kg build
"$py" -B ../../x/kg/test_briefing.py
"$py" -B ../../x/kg/test_weighted.py
"$py" -B ../../x/il/il.py check ../../x/il/X36.il
"$py" -B ../../x/kg/reuse.py --audit-all X36-
