#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
export X37_CHECK=1
for op in replace shared mid check feedback page_range; do
    python3 -B experiments/X37/"$op".py
done
python3 -B experiments/X37/review.py --check
