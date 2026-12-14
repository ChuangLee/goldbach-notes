#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -m unittest discover -s . -p 'test*.py'
python3 rank.py
python3 probe.py
