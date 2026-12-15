#!/bin/sh
# From any directory. Frozen data by default, optionally followed by live questions.
set -eu
cd "$(dirname "$0")/../.."
dir=experiments/X51
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONHASHSEED=0
unset PYTHONOPTIMIZE
run_python() {
    case "$(uname -s)" in
        Linux) tools/run-limited.sh python3 -B "$@" ;;
        *) python3 -B "$@" ;;
    esac
}
table() {
    echo "== $1"
    # Preserve the producer's exit status independently of cmp.
    run_python "$dir/$1.py" > "$tmp"
    cmp "$tmp" "$dir/$1.json"
}
check() {
    echo "== $1"
    run_python "$dir/$1.py" --check
}
tmp=$(mktemp "${TMPDIR:-/tmp}/x51.XXXXXXXX")
trap 'rm -f "$tmp"' EXIT
case "${1:-all}" in
    quick|all|core|reviews|live) ;;
    *) echo 'replay.sh [quick|core|reviews|live|all]' >&2; exit 2 ;;
esac
if [ "${1:-all}" = live ]; then
    for file in proof isolate visible; do run_python "$dir/$file.py" --live; done
    run_python x/kg think blind
    exit
fi
if [ "${1:-all}" != reviews ]; then
    table base
    for name in systems intuition interview visible product density; do check "$name"; done
    if [ "${1:-all}" = quick ]; then exit; fi
    for name in answer zero extra failures group_test recombination border contend resolve \
                permutation check_permutation synthesize tiles ten ten_check invent contents \
                walk branches magnify proof isolate stimulate bridge joint_effect joint_sources; do
        check "$name"
    done
fi
if [ "${1:-all}" != core ]; then
    for name in transfer-solver transfer-grade transfer-minimum transfer-original zero-check \
                zero-check-shifts graph-transfer graph-review-airy limit-review limit-review-gauss packing-check; do
        check "reviews/$name"
    done
    run_python "$dir/reviews/intrinsic.py" --scan --check
    check reviews/scope-check
    check reviews/joint-check
    for name in graph-attack airy-check; do table "reviews/$name"; done
    echo '== reviews/check-j'
    run_python "$dir/reviews/check-j.py" > "$tmp"
    run_python - "$tmp" "$dir/reviews/check-j.json" <<'PY'
import json, sys
from pathlib import Path
x, y = (json.loads(Path(f).read_bytes()) for f in sys.argv[1:])
a, b = (r.pop("diagnostic_18") for r in (x, y))
assert x == y  # Exact integer intervals and witnesses
def compare(x, y):
    if isinstance(x, list):
        assert len(x) == len(y)
        for u, v in zip(x, y):
            compare(u, v)
    elif isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            compare(x[k], y[k])
    elif isinstance(x, (float, int)):
        assert abs(x-y) <= 1e-12
    else:
        assert x == y
compare(a, b)
PY
fi
