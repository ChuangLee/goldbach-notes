#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
if [ -z "${PYTHON:-}" ] && ! "$py" -B -c 'import numpy' 2>/dev/null && [ -x "$HOME/miniforge3/envs/py312/bin/python3" ]; then
    py="$HOME/miniforge3/envs/py312/bin/python3"
fi
"$py" -B -c 'import sys,numpy; assert sys.flags.optimize==0'
"$py" -B ../../x/kg/test_layers.py
"$py" -B ../../x/rev/test_admit.py
"$py" -B test_m66.py
"$py" -B - <<'PY'
import subprocess,sys
from pathlib import Path
for out,args in [
    ('exhaust','exhaust.py'),('primary','scan.py primary'),('transfer','scan.py transfer'),
    ('frozen','freeze.py'),('comparison','compare.py'),('adapt','adapt.py'),('repair','repair.py'),
    ('old','boundary.py 0?11'),('new','boundary.py 0??1'),('boundary','boundary.py'),
    ('witness','witness.py'),('first','catalog.py case'),('priority','priority.py'),
    ('../../x/kg/fibers/M66-same','catalog.py fiber'),('team','team.py')]:
    result = subprocess.check_output([sys.executable,'-B',*args.split()])
    if result!=Path(out+'.json').read_bytes():
        raise SystemExit('changed output '+out)
    print('OK',out,flush=True)
PY
(cd ../.. && "$py" -B x/il/il.py replay x/il/M66.il)
"$py" -B ../X29/live.py
