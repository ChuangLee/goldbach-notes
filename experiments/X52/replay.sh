#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B map.py
python3 -B motion.py
python3 -B escape.py
python3 -B lower.py
python3 -B probe.py 34 50 52 82 108 202 682 1078 110332 > probes.jsonl
python3 -B gap.py > gap.txt
