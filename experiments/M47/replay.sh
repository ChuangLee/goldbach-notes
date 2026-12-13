#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -B machine.py "$out/result.json"
cmp result.json "$out/result.json"
python3 -B - <<'PY'
from machine import SMALL, dictionary, read, sample, transform
ms, _, _, _, delta = sample()
gate, shifts = max(dictionary(ms, delta), key=lambda pair: pair[0]['energy'])
den, silent = read('silent.z')
for weights in (delta, silent):
    for h in shifts[::1200]:
        bit = lambda m: gate['word'][sum((m+h) % q == 0 for q in SMALL)]
        direct = sum(w for m, w in zip(ms, weights) if bit(m))
        assert transform(ms, weights, [h], gate['code']) == [direct]
print(gate)
PY
python3 -B r12.py > "$out/r12.json"
cmp r12.json "$out/r12.json"
