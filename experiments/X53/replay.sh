#!/bin/sh
set -eu
cd "$(dirname "$0")"
export VECLIB_MAXIMUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
python3 -B weights.py > profile.json
python3 -B hostile.py > hostile.json
python3 -B energy.py > energy.json
python3 -B hilbert.py > hilbert.json
