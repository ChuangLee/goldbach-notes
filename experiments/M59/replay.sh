#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B run.py
python3 -B square.py
python3 -B check.py
python3 -B extend.py
python3 -B paired.py
python3 -B share.py
python3 -B share.py --exact
python3 -B share.py --proper
python3 -B team.py
