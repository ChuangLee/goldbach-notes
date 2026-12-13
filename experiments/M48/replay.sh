#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B - <<'PY'
from pathlib import Path
import json
from clockbag import advance, run, triples
if not __debug__:
    raise SystemExit("Replay requires assertions enabled")
# Direct pair writes and nonconstant triples on short anonymous circles.
for p in (5, 9):
    for word in range(1 << p):
        sites = {i for i in range(p) if word >> i & 1}
        out = hits = 0
        for x in sites:
            for y in sites:
                z = (2*y-x) % p
                out ^= 1 << z
                hits += x != y and z in sites
        assert (advance(word, p), triples(word, p)) == (out, hits)
actual = run(Path('trio.bin'))
assert actual == json.loads(Path('run.json').read_text())
print(actual)
PY
