#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
if ! "$py" -B -c 'import numpy' 2>/dev/null && [ -z "${PYTHON:-}" ] && [ -x "$HOME/miniforge3/envs/py312/bin/python3" ]; then
    py="$HOME/miniforge3/envs/py312/bin/python3"
fi
"$py" -B -c 'import numpy,sys; assert sys.flags.optimize==0'
"$py" -B ../../x/kg/test_memory.py
"$py" -B ../../x/kg/test_procedure.py
"$py" -B test_x29.py
check_json() {
    expected=$1
    shift
    printf 'Replaying %s\n' "$expected"
    "$py" -B "$@" | diff -q "$expected" -
}
check_json frames.json frames.py
check_json rule.json synthesize.py
check_json train.json search.py train
check_json test.json search.py test
for file in examples learn audit; do
    check_json "$file.json" evidence.py "$file"
done
check_json flip.json flip.py
check_json ../../x/kg/fibers/X29-avoid.json catalog.py fiber
"$py" -B - <<'PY'
from catalog import catalog,vm
lib = vm.catalog()
for row in catalog():
    assert lib[row['id']]==row,row['id']
PY
check_json team.json team.py
"$py" -B live.py
