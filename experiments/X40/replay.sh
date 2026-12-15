#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
python3 -B experiments/X40/discover.py --check
python3 -B experiments/X40/transfer.py --check
