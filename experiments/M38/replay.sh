#!/bin/sh
set -eu
d=experiments/M38
"${PYTHON:-python3}" - "$d" <<'PY'
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys

d = Path(sys.argv[1])
with TemporaryDirectory() as tmp:
    run([sys.executable, d/'run.py', tmp], check=True)
    for name in ('cell.bin', 'join.bin', 'cross.bin', 'symbols.json'):
        if (Path(tmp)/name).read_bytes() != (d/name).read_bytes():
            raise SystemExit('mismatch in '+name)
PY
