#!/bin/sh
# Run from the repository root. PYTHON may point to a NumPy-enabled interpreter.
set -eu
PYTHON="${PYTHON:-python3}"
case "${1:-}" in
    "") ;;
    --live) "$PYTHON" -B experiments/M65/audit.py ;;
    *) printf 'Use --live for the independent arithmetic checks.\n' >&2
       exit 2 ;;
esac
for script in lattice sample minimal transfer reopen programs team
do
    "$PYTHON" -B "experiments/M65/$script.py" "$@"
done
"$PYTHON" -B x/il/il.py check x/il/M65.il
"$PYTHON" -B x/il/il.py replay x/il/M65.il
"$PYTHON" -B x/kg/reuse.py --audit-all M65-
