#!/bin/sh
set -eu
d=experiments/M36
py=${PYTHON:-python3}
"$py" - "$d" <<'PY'
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

folder = Path(sys.argv[1])
with TemporaryDirectory() as tmp:
    for program in ('forge.py', 'listen.py'):
        run([sys.executable, folder/program, tmp], check=True)
    for name in ('layout.json', 'board.bin', 'delta.json'):
        if (folder/name).read_bytes() != (Path(tmp)/name).read_bytes():
            raise SystemExit('mismatch in '+name)
    run([sys.executable, folder/'forge.py', tmp, '65536'], check=True)
    run([sys.executable, folder/'listen.py', tmp], check=True)
    if (folder/'transfer.json').read_bytes() != (Path(tmp)/'delta.json').read_bytes():
        raise SystemExit('mismatch in transfer.json')
PY
