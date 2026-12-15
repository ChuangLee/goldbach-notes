#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
python3 -B experiments/X49/reuse.py --check
python3 -B experiments/X49/shadow.py --check
python3 -B x/kg think panel experiments/X49/reviews/rare-transfer.json
python3 -B experiments/X49/questions.py --check
