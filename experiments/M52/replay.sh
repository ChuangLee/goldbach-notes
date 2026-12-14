set -eu
cd "$(dirname "$0")"
python3 -B test_carry.py
python3 -B carry.py | diff -u run.json -
python3 -B blind.py | diff -u blind.json -
