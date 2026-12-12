"""Replay the archived T7 interval certificates without writing into T7-duality."""

import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


SOURCE = Path(__file__).resolve().parents[1] / "T7-duality"


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    with tempfile.TemporaryDirectory(prefix="r3-t7-") as directory:
        work = Path(directory)
        inputs = ("*.py", "certificate-*.json", "certificate-2310-matrix.npz",
                  "grid.csv", "grid-duals.csv", "twins-cut-duals.csv", "twins-cuts-*.npz")
        for pattern in inputs:
            for path in SOURCE.glob(pattern):
                shutil.copyfile(path, work / path.name)
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
        env.pop("PYTHONOPTIMIZE", None)  # The verifiers use Python assertions.
        for script in ("budgets.py", "verify.py", "verify_duals.py", "check_matrix.py"):
            subprocess.run([sys.executable, "-B", script], cwd=work, env=env, check=True)
        for name in ("ap-budgets.csv", "early-zero.csv", "closed-dual.csv",
                     "interval-duals.csv", "matrix-2310-audit.csv"):
            assert read_rows(work / name) == read_rows(SOURCE / name), name
        simple, = [r for r in read_rows(work / "closed-dual.csv") if r["N"] == "60"]
        full, = [r for r in read_rows(work / "interval-duals.csv")
                 if (r["N"], r["Q"], r["target"], r["k"]) == ("60", "12", "gold", "5")]
        assert simple["signed_lower"] == "15.429751"
        assert full["rigorous_lower_rounded_down"] == "36.318264"
        print("N=60 C5:", simple["signed_lower"], full["rigorous_lower_rounded_down"])
        print("All five regenerated CSV tables match the archive.")


if __name__ == "__main__":
    main()
