"""Replay the published L7 scan and detail pass, including the random ratio range."""
import contextlib
import io
from pathlib import Path
import runpy
import sys

import numpy as np

L7 = Path(__file__).resolve().parent.parent / "L7-logconcave"


def replay(script, *args):
    original = sys.argv
    try:
        sys.argv = [str(L7 / script), *args]
        with contextlib.redirect_stdout(io.StringIO()) as output:
            scope = runpy.run_path(str(L7 / script))
        return scope, output.getvalue()
    finally:
        sys.argv = original


def main():
    scope, output = replay("scan.py", "200000", "400", "3000000", "12000000")
    assert output.encode() == (L7 / "out-200000.txt").read_bytes()
    print(output, end="")
    ratios = []
    for n in scope["extra"]:
        primes = scope["ps"]
        c = np.bincount(scope["om"][n-primes[:primes.searchsorted(n-1)]])
        ratios.append((int(c[2])**2 / (int(c[1])*int(c[3])), n))
    print("Random ratio endpoints", min(ratios), max(ratios))
    _, detail = replay("detail.py", "200000")
    print(detail, end="")


if __name__ == "__main__":
    main()
