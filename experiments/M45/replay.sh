#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -B run.py "$out"
cmp "$out/duet.json" duet.json
cmp "$out/run.json" run.json
python3 -B - <<'PY'
import json
from duet import advance, load, sums
pair, seeds, letters = load('duet.json')
with open('run.json') as f:
    report = json.load(f)
for z, expected in zip(seeds, report['packet']):
    assert all(g.emit(x) == x for g, x in zip(pair, z))
    assert sorted(sums(advance(pair, z, letters)).items()) == list(map(tuple, expected))
for row in report['serial']:
    for col, z in enumerate(row['states']):
        state = tuple(map(frozenset, z))
        assert sorted(sums(state).items()) == list(map(tuple, row['read']))
        for n, target in zip(letters, row['next']):
            assert list(map(sorted, advance(pair, state, [n]))) == report['serial'][target]['states'][col]
PY
