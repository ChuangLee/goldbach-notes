#!/bin/sh
# Run on [B]. NumPy is only needed by the independent moment checks.
set -eu
cd "$(dirname "$0")/../.."
for split in dev test
do
  python3 -B experiments/X46/reviews/transfer-oracle.py input "$split" |
    python3 -B experiments/X46/transfer.py --check
  python3 -B experiments/X46/reviews/transfer-oracle.py check "$split" "experiments/X46/proposal-$split.json"
done
python3 -B experiments/X46/arc.py --check
python3 -B experiments/X46/check.py --check
python3 -B experiments/X46/reviews/intrinsic-check.py --reverse --addresses |
  cmp - experiments/X46/reviews/intrinsic-data.json
python3 -B x/kg think lift experiments/X46/example.json
