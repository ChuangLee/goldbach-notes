#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python3.11 -B "$base/lift.py"
python3.11 -B "$base/tables.py"
python3.11 -B "$base/design.py"
python3.11 -B "$base/capacity.py"
python3.11 -B "$base/two.py"
python3.11 -B "$base/three.py"
python3.11 -B "$base/perm.py"
python3.11 -B "$base/xor.py" | diff -u "$base/xor.json" -
python3.11 -B "$base/lift.py" --pair 3 4 2 | python3.11 -B "$base/tables.py" - | python3.11 -B -c '
import sys, json
from fractions import Fraction
v=json.load(sys.stdin)
x=v["curve"][-1]
assert v["first"]==3 and Fraction(x["adaptive"])/Fraction(x["fixed"])==Fraction(8,3)
print("generated pair, t=3",x["adaptive"],x["fixed"])
'
