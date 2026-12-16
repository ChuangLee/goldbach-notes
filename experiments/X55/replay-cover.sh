#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B cover.py
python3 -B simultaneous.py
python3 -B large.py
