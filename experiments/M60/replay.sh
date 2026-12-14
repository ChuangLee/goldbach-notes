#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
m=experiments/M60
export PYTHONOPTIMIZE=0
for name in cube:frozen search:shift check:certificate threshold:threshold local:local verify_words:verification team:fusion; do
    python3 "$m/${name%:*}.py" | cmp - "$m/${name#*:}.json"
done
if [ "${1:-}" = --search ]; then
    for name in words locked; do
        python3 "$m/$name.py" | cmp - "$m/$name.json"
    done
fi
python3 -m unittest discover -s "$m"
python3 x/il/il.py check x/il/M60.il
python3 x/kg/reuse.py --audit-all M60-
