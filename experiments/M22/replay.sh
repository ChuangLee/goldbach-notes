#!/bin/sh
set -eu
py=${PYTHON:-python3}
d=experiments/M22
tmp=$(mktemp -d)
echo "$tmp"
"$py" - "$d" <<'PY'
import json
from pathlib import Path
import sys
d = Path(sys.argv[1])
sys.path.insert(0, str(d))
from contact import repair
for n in (563, 1899):
    tape = json.loads((d/f'touch{n}.json').read_text())
    edit = repair(tape)
    assert json.loads(json.dumps(edit)) == json.loads((d/f'edit{n}.json').read_text())
    print(n, len(tape['joint']), edit)
PY
if [ "${1:-}" = grow ]; then
  export FUSE="$tmp/fuse.so"
  c++ -std=c++17 -O3 -fPIC -shared experiments/M15/fuse.cpp -o "$FUSE"
  for script in mature contact extend read; do
    "$py" "$d/$script.py" "$tmp"
  done
  for record in touch563 touch1899 edit563 edit1899 readout; do
    cmp "$d/$record.json" "$tmp/$record.json"
  done
fi
