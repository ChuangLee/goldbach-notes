#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 power.py
python3 windows.py
python3 tiles.py
python3 couple.py
python3 lift.py
python3 library.py
python3 -m unittest test_m51
python3 verify.py --full
