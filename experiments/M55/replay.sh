#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B check.py
if [ "$#" -eq 0 ]; then exit 0; fi
if [ "$1" != "--full" ]; then exit 2; fi
tempdir=$(mktemp -d)
trap 'rm -f "$tempdir/cover" "$tempdir/cover.txt" "$tempdir/block" "$tempdir/block.txt"; rmdir "$tempdir"' EXIT
compiler=${CXX:-c++}
"$compiler" -std=c++17 -O3 -Wall -Wextra block_check.cpp -o "$tempdir/block"
"$tempdir/block" > "$tempdir/block.txt"
cmp "$tempdir/block.txt" block.txt
"$compiler" -std=c++17 -O3 -Wall -Wextra cover.cpp -o "$tempdir/cover"
"$tempdir/cover" 5 7 11 13 17 19 23 29 31 37 41 43 47 53 > "$tempdir/cover.txt"
cmp "$tempdir/cover.txt" cover.txt
python3 -B search.py --check
python3 -B extend.py --check
