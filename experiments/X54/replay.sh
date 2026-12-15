#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "$#" = 1 ] && [ "$1" = parity ]; then
    exec sh replay-parity.sh parity
fi
if [ "$#" = 0 ]; then
    sh replay-parity.sh
    sh replay-bucket.sh
    sh replay-audit.sh
    for job in group local crosscheck recover
    do
        python3 -B "$job.py" . | cmp - "$job.json"
        printf 'verified %s\n' "$job"
    done
    for job in moments pairjump
    do
        python3 -B "$job.py" | cmp - "$job.json"
        printf 'verified %s\n' "$job"
    done
    python3 -B verify_pairjump.py | cmp - pairjump-check.json
elif [ "$#" != 1 ] || [ "$1" != query ]; then
    echo 'Usage: sh replay.sh [parity|query]' >&2
    exit 2
fi
python3 -B check.py --verify
python3 -B upper.py --verify
python3 -B cost.py | cmp - cost.json
python3 -B exact.py | cmp - exact.json
printf 'verified whole-window certificates\n'
