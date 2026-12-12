"""Cold run: raw M01 window. The fitted codec never supplies measurements."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
M01 = ROOT.parent / 'M01'
sys.path.insert(0, str(M01))
from window import explore


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--jobs', type=int, default=6)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    spec = json.loads((ROOT/'prediction.json').read_text())
    meta = json.loads((M01/'model.json').read_text())
    run = explore(meta, spec['cap'], args.jobs, spec['fields'])
    args.out.write_text(json.dumps(run, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    main()
