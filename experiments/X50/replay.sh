#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python3 -B budget.py > "$d/budget"
cmp "$d/budget" budget.json
case "$(uname -s)" in
    Darwin) compiler=/usr/bin/clang++ ;;
    *) compiler=c++ ;;
esac
"$compiler" -std=c++17 -O3 audit.cpp -o "$d/audit"
targets=$(python3 -B -c 'import json; p=json.load(open("plan.json")); print(*p["pilot"],*p["transfer"])')
"$d/audit" $targets 156165034 160000000 167772172 > "$d/all"
python3 -B check.py "$d/all" > "$d/checks"
cmp "$d/checks" checks.json
"$d/audit" --bands $targets 156165034 160000000 167772172 > "$d/bands"
python3 -B split.py "$d/bands" > "$d/split"
cmp "$d/split" split.json
echo 'X50 OK · integer bounds, 13 windows, original and shifted labels, counterexamples and joint profiles'
