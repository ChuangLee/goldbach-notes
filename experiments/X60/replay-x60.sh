#!/bin/sh
set -eu
cd "$(dirname "$0")"
for program in sparse_probe quotient_checks walsh_check
do
  python3 -B "$program.py" | python3 -B -c '
import json,sys
result=json.load(sys.stdin)
reference=json.load(open(sys.argv[1]+".json"))
if "roots" in result:
    for obj in (result,reference):
        assert obj["roots"].pop("max_floating_error") < 1e-10
assert result==reference
print(sys.argv[1], "OK")
' "$program"
done
