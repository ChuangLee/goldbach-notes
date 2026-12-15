#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
for op in ends tables matching; do
    python3 -B experiments/X42/"$op".py --check
done
