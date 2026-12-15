#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/bucket.json" "$work/bucket-witness.json" "$work/bucket-check.json"; rmdir "$work"' EXIT
python3 -B bucket.py --witness "$work/bucket-witness.json" > "$work/bucket.json"
python3 -B verify_bucket.py --summary "$work/bucket.json" --witness "$work/bucket-witness.json" > "$work/bucket-check.json"
for f in bucket.json bucket-witness.json bucket-check.json
do
    cmp "$work/$f" "$f"
done
