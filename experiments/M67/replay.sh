#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
src=experiments/M67
py=${PYTHON:-python3}
work=$(mktemp -d "${TMPDIR:-/tmp}/M67.XXXXXXXX")
trap 'rm -f "$work/syndrome" "$work/result" && rmdir "$work"' EXIT
if [ -z "${CXX:-}" ] && [ -x /usr/bin/clang++ ]; then CXX=/usr/bin/clang++; fi
"${CXX:-c++}" -std=c++17 -O3 "$src/syndrome.cpp" -o "$work/syndrome"
"$py" -B -c 'import sys; assert not sys.flags.optimize'
M67_SYNDROME="$work/syndrome" "$py" -B -m unittest discover -s "$src"
"$py" -B x/kg/test_trade.py
"$py" -B x/il/il.py replay x/il/M67.il
check() {
    name=$1
    shift
    "$py" -B "$@" >"$work/result"
    cmp "$work/result" "$src/$name.json"
    echo "OK $name"
}
check profile "$src/verify.py" "$work/syndrome"
for name in priority programs transfer frames team; do
    check "$name" "$src/$name.py"
done
