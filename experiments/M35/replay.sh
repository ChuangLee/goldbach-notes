#!/bin/sh
set -eu
d=experiments/M35
py=${PYTHON:-python3}
"$py" - "$d" <<'PY'
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

folder = Path(sys.argv[1])
with TemporaryDirectory() as work:
    run([sys.executable, folder/'run.py', work], check=True)
    for name in ('orders.json', 'duet.bin'):
        if (folder/name).read_bytes() != (Path(work)/name).read_bytes():
            raise SystemExit('mismatch in '+name)
PY
"$py" "$d/play.py"
