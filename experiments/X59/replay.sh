#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
cd "$here"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -B checks.py > "$work/checks.json"
cmp checks.json "$work/checks.json"
python3 -B audit.py > "$work/audit.json"
cmp audit.json "$work/audit.json"
cp twist.py "$work/"
python3 -B "$work/twist.py" >"$work/stdout"
python3 -B - "$work/twist.json" <<'PY'
import json, math, sys
def same(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:
            same(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):
            same(x,y)
    elif isinstance(a,float):
        assert math.isclose(a,b,abs_tol=1e-11,rel_tol=1e-12),(a,b)
    else:
        assert a==b,(a,b)
same(json.load(open("twist.json")),json.load(open(sys.argv[1])))
print("X59 checks, audit, twist passed")
PY
