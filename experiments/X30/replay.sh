#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
if ! "$py" -B -c 'import numpy' 2>/dev/null && [ -z "${PYTHON:-}" ] && [ -x "$HOME/miniforge3/envs/py312/bin/python3" ]; then
    py="$HOME/miniforge3/envs/py312/bin/python3"
fi
"$py" -B -c 'import numpy,sys; assert sys.flags.optimize==0'
"$py" -B ../../x/kg/test_ladder.py
"$py" -B ../../x/il/test_judge.py
"$py" -B test_x30.py
for step in trial repair orbits challenge join product catalog; do
    "$py" -B "$step.py"
done
"$py" -B transfer.py
"$py" -B context.py
"$py" -B ../../x/il/il.py judge X30
"$py" -B ../../x/il/il.py replay ../../x/il/X30.il
"$py" -B ../../x/kg/reuse.py --audit-all X30-
"$py" -B - <<'PY'
from trial import HERE,sys
import subprocess
assert subprocess.check_output([sys.executable,'-B','team.py'])==(HERE/'team.json').read_bytes()
PY
