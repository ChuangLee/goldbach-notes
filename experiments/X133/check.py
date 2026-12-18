"""Replay all 21 saved X133 programs without modifying the saved outputs."""
import hashlib
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    jobs = [path for path in sorted(root.rglob('*.py')) if path != Path(__file__).resolve()]
    if len(jobs) != 21:
        raise SystemExit(f"expected 21 replay programs, found {len(jobs)}")
    for path in jobs:
        expected = path.with_suffix('.json')
        if path == root/'prime'/'replay.py':
            expected = path.with_name('counts.json')
        result = subprocess.run([sys.executable, '-B', str(path)],
                                cwd=root.parents[1], check=True,
                                stdout=subprocess.PIPE)
        if expected.read_bytes() != result.stdout:
            raise SystemExit(f"output changed for {path.relative_to(root)}")
        print(hashlib.sha256(result.stdout).hexdigest()[:12], path.relative_to(root), flush=True)


if __name__ == '__main__':
    main()
