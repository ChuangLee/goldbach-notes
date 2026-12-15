#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmpdir=$(mktemp -d)
files="parity parity-witness packets ap_check lowbits"
if test "$#" -eq 0; then
    files="$files triples residue common common-primes height uniform carry swaps swaps-witness"
elif test "$1" != parity || test "$#" -ne 1; then
    rmdir "$tmpdir"
    printf '%s\n' 'Usage: sh replay.sh [parity]' >&2
    exit 2
fi
cleanup() {
    for item in $files; do
        rm -f "$tmpdir/$item.json"
    done
    rmdir "$tmpdir"
}
trap cleanup EXIT
for item in packets ap_check lowbits; do
    python3 -B "$item.py" > "$tmpdir/$item.json"
done
python3 -B parity.py "$tmpdir/parity-witness.json" > "$tmpdir/parity.json"
python3 -B verify_parity.py "$tmpdir/parity-witness.json"
if test "$#" -eq 0; then
    for item in triples residue height uniform carry; do
        python3 -B "$item.py" > "$tmpdir/$item.json"
    done
    python3 -B common.py "$tmpdir/common-primes.json" > "$tmpdir/common.json"
    python3 -B swaps.py "$tmpdir/swaps-witness.json" > "$tmpdir/swaps.json"
    python3 -B verify_swaps.py "$tmpdir/swaps-witness.json"
fi
for item in $files; do
    cmp "$item.json" "$tmpdir/$item.json"
done
printf '%s\n' "Verified $files."
