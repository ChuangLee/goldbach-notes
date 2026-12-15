#!/bin/sh
set -eu
cd "$(dirname "$0")"
for job in audit_shapes odd_path twist_check twist_layers
do
    python3 -B "$job.py" | cmp - "$job.json"
    printf 'verified %s\n' "$job"
done
