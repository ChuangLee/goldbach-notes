#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
dir=experiments/M64
python3 -c 'if not __debug__: raise RuntimeError("run without -O")'
for key in shifts design check chain price exact orient repeat team
do
    name=$key
    if [ "$key" = price ]; then name=support_price; fi
    python3 "$dir/$name.py" | cmp - "$dir/$key.json"
done
python3 "$dir/panels.py"
python3 "$dir/certificates.py"
python3 -m unittest discover -s "$dir"
python3 x/kg/reuse.py --audit-all M64- > /dev/null
if [ "${1:-}" = --search ]; then
    for key in exact orient repeat
    do
        "${NUMPY_PYTHON:-python3.12}" "$dir/$key.py" --search | cmp - "$dir/$key.json"
    done
fi
