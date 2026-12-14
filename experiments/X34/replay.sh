#!/bin/sh
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
if ! "$py" -B -c 'import numpy' 2>/dev/null && [ -z "${PYTHON:-}" ] && [ -x "$HOME/miniforge3/envs/py312/bin/python3" ]; then
    py="$HOME/miniforge3/envs/py312/bin/python3"
fi
"$py" -B -c 'import numpy,sys; assert sys.flags.optimize==0 and sys.version_info>=(3,10)'
export X34_CHECK=1
run_x34_part() {
    echo "X34 $*"
    "$py" -B "$@"
}
run_x34_part ../../x/kg build
run_x34_part mine.py
run_x34_part tiles.py first
run_x34_part tiles.py test
for part in laws lift verify twins check_twins transfer_law ask check_ask wire check_wire history reading address_replay transition team revision menu_scale check_scale erase check_erase observers decode_scale check_decode prefix check_prefix; do
    run_x34_part "$part.py"
done
if [ "${1:-}" = "--tokens" ] || [ "${2:-}" = "--tokens" ]; then
    run_x34_part lexicon_eval.py
    run_x34_part context.py --tokens
fi
if [ "${1:-}" = "--timing" ] || [ "${2:-}" = "--timing" ]; then
    run_x34_part benchmark.py
fi
for part in test_think test_channel test_reading test_pivotal test_observer test_lexicon test_decode test_ordered; do
    run_x34_part "../../x/kg/$part.py"
done
run_x34_part ../../x/il/il.py check ../../x/il/X34.il
run_x34_part ../../x/kg/reuse.py --audit-all X34-
run_x34_part ../../x/kg think audit
