#!/bin/sh
set -eu
py=${PYTHON:-python3}
d=experiments/M23
tmp=$(mktemp -d)
echo "$tmp"
"$py" "$d/lift.py" "$tmp/operator.json"
cmp "$tmp/operator.json" "$d/operator.json"
"$py" - "$d" <<'PY'
import json
from pathlib import Path
import sys
d = Path(sys.argv[1])
for q in json.loads((d/'readout.json').read_text()):
    n = q['n']
    p = json.loads((d/f'path{n}.json').read_text())
    assert q['depths'] == [len(s['levels'])-1 for s in p['stages']]
    t = q['target']
    print(n, p['root'], t['root'], t['diff'])
    for depth, ports in enumerate(t['arms']):
        if len(ports) == 2:
            print(depth, ports, t['read'][depth], sum(t['read'][depth]))
    for wave in t['return']:
        print(wave['k'], wave['pair'], '->', wave['ports'][1], wave['read'][1])
PY
if [ "${1:-}" = grow ] || [ "${1:-}" = branch ]; then
  export FUSE="$tmp/fuse.so"
  c++ -std=c++17 -O3 -fPIC -shared experiments/M15/fuse.cpp -o "$FUSE"
  if [ "$1" = grow ]; then
    "$py" "$d/crawl.py" "$tmp" 563 1899
    for n in 563 1899; do
      cmp "$tmp/path$n.json" "$d/path$n.json"
    done
  fi
  "$py" "$d/branch.py" "$tmp"
  cmp "$tmp/readout.json" "$d/readout.json"
fi
