#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B window.py
python3 -B floor.py
python3 -B reserve.py
python3 -B words.py
if [ "${1-}" = "--search" ]; then python3 -B boundary.py; fi
python3 -B verify.py
python3 -B single.py
python3 -B history.py
python3 -B team.py
cd ../..
python3 x/kg/reuse.py --audit-all M63-
python3 x/kg grow --check-values
