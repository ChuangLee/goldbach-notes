#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
python3 experiments/X26/replay.py | cmp - experiments/X26/history.json
python3 experiments/X26/replay.py --m58 | cmp - experiments/X26/m58.json
python3 experiments/X26/check.py | cmp - experiments/X26/readout.json
python3 experiments/X26/team.py
python3 experiments/X26/benchmark.py
python3 x/kg/reuse.py --audit-all X26-
python3 x/il/il.py check x/il/X26.il
python3 -m unittest discover -s x/il
python3 -m unittest discover -s x/kg
