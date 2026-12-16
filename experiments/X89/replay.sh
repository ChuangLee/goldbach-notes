#!/bin/sh
# Recheck the published integers, do not repeat the LP search.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/check" "$tmp/capacity" "$tmp/box" "$tmp/old" "$tmp/new"; rmdir "$tmp"' EXIT
python3 -B longpair_cert.py > "$tmp/check"
cmp longpair_cert.json "$tmp/check"
c++ -O3 -std=c++17 capacity.cpp -o "$tmp/capacity"
c++ -O3 -std=c++17 box_bound.cpp -o "$tmp/box"
"$tmp/capacity" 8192 3 > "$tmp/old"
"$tmp/box" 8192 > "$tmp/new"
python3 -B - "$tmp" <<'PY'
from pathlib import Path
from fractions import Fraction
import sys,json
r=Path(sys.argv[1])
def check(name,ref):
    a=json.loads((r/name).read_text())
    assert a in list(map(json.loads,Path(ref).read_text().splitlines()))
    return a
old=check('old','capacity.jsonl')
new=check('new','box_bound.jsonl')
assert old['grid']==new['grid']==8192
assert Fraction(int(old['upper_num']),int(old['den']))<Fraction(244896002,10**9)
a,b=new['values']
assert a['extra']==0 and b['extra']==1
assert Fraction(int(a['upper_num']),int(new['scale_square']))<Fraction(244889949,10**9)
cap=Fraction(int(b['upper_num']),int(new['scale_square']))
assert cap < Fraction(170141528,10**9)
assert 1-4*cap>Fraction(319433888,10**9)
print('OK 8192, 0.244896002 / 0.244889949 / 0.170141528, constant term 0.319433888')
PY
