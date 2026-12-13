#!/bin/sh
set -eu
d=experiments/M39
"${PYTHON:-python3}" - "$d" <<'PY'
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys

d = Path(sys.argv[1])
with TemporaryDirectory() as tmp:
    root = Path(tmp)
    run([sys.executable, d/'run.py', tmp], check=True)
    for name in ('words.bin', 'reader.bin', 'state.bin', 'hole.bin', 'writer.json',
                 'free.bin', 'mod6.bin', 'result.json'):
        if (root/name).read_bytes() != (d/name).read_bytes():
            raise SystemExit('mismatch in '+name)
    repacked = root/'repacked.bin'
    run([sys.executable, d/'write.py', d.parent/'M38'/'cell.bin', repacked], check=True)
    if repacked.read_bytes() != (d/'state.bin').read_bytes():
        raise SystemExit('writer mismatch')
    decoded = root/'decoded.bin'
    run([sys.executable, d/'read.py', root/'state.bin', root/'reader.bin', decoded], check=True)
    if decoded.read_bytes() != (d.parent/'M38'/'cell.bin').read_bytes():
        raise SystemExit('message mismatch')
    run([sys.executable, d.parent/'M38'/'feel.py', decoded], check=True)
PY
