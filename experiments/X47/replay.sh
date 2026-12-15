#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
X47_PY=${PYTHON:-python3}
X47_TMP=$(mktemp -d)
trap 'rm -rf "$X47_TMP"' EXIT HUP INT TERM
"$X47_PY" -B experiments/X47/audit.py > "$X47_TMP/audit.json"
cmp "$X47_TMP/audit.json" experiments/X47/audit.json
if [ "${1:-}" = '--fold' ]; then
    "$X47_PY" -B experiments/X47/fold_probe.py > "$X47_TMP/fold.json"
    "$X47_PY" - "$X47_TMP/fold.json" <<'PY'
import json,sys
def check(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:check(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):check(x,y)
    elif isinstance(a,float):assert abs(a-b)<=2e-9,(a,b)
    else:assert a==b,(a,b)
check(json.load(open(sys.argv[1])),json.load(open('experiments/X47/fold.json')))
print('X47 exact ledgers, matching tables and folded readings: OK')
PY
else
    echo 'X47 exact ledgers and matching tables: OK'
fi
