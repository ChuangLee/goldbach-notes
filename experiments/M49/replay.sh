#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B - <<'PY'
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys
import fork

if not __debug__:
    raise SystemExit("Enable assertions for replay")
with TemporaryDirectory() as tmp:
    subprocess.run([sys.executable, "-B", "experiment.py", tmp], check=True)
    for name in ("grammar.json", "run.json", "switch.json"):
        assert Path(name).read_bytes() == (Path(tmp)/name).read_bytes(), name

packet = json.loads(Path("switch.json").read_text())
for opening in packet["open"]:
    closing, = fork.dispatch(packet, opening)
    for mask in (opening, closing, opening | closing):
        direct = {d: sum(c["sign"] for j, c in enumerate(packet["cells"])
                         if mask >> j & 1 and c["m"] % d == 0)
                  for d in range(1, 257)}
        assert {k: v for k, v in direct.items() if v} == fork.effect(packet, mask)
    print(f"{opening:02x} {closing:02x}", dict(fork.effect(packet, opening)))
PY
