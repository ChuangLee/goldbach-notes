#!/bin/sh
set -eu
d=experiments/M37
py=${PYTHON:-python3}
"$py" - "$d" <<'PY'
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

folder = Path(sys.argv[1])
with TemporaryDirectory() as tmp:
    for program in ('run.py', 'ports.py'):
        run([sys.executable, folder/program, tmp], check=True)
    for path in Path(tmp).iterdir():
        if path.read_bytes() != (folder/path.name).read_bytes():
            raise SystemExit('mismatch in '+path.name)
PY
