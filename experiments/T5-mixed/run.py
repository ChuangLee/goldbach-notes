"""Reproduce the six per-modulus tables and all derived tables."""
import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
TARGETS = (1_000_000, 1_048_576, 9_699_690, 10_000_000, 99_999_982, 100_000_000)


def cutoff(n, numerator, denominator):
    """Integer floor(n**(numerator/denominator)), with exact comparisons."""
    low, high = 0, n + 1
    bound = n**numerator
    while low + 1 < high:
        mid = (low + high) // 2
        if mid**denominator <= bound:
            low = mid
        else:
            high = mid
    return low


def compile_counter(binary):
    subprocess.run([os.environ.get("CC", "cc"), "-std=c17", "-O3", "-Wall", "-Wextra",
                    "-pedantic", str(ROOT / "measure.c"), "-lm", "-o", str(binary)], check=True)


def read_raw(n):
    with gzip.open(ROOT / f"columns-{n}.csv.gz", "rt", encoding="ascii", newline="") as src:
        return list(csv.DictReader(src))


def make_columns(n, binary):
    qmax = cutoff(n, 3, 5)
    destination = ROOT / f"columns-{n}.csv.gz"
    with tempfile.NamedTemporaryFile(dir=ROOT, delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        with tmp_path.open("wb") as file, gzip.GzipFile(
            filename="", fileobj=file, mode="wb", mtime=0, compresslevel=6
        ) as writer, subprocess.Popen([str(binary), str(n), str(qmax)], stdout=subprocess.PIPE) as proc:
            shutil.copyfileobj(proc.stdout, writer)
            if proc.wait():
                raise RuntimeError(f"counter failed at N={n}")
        tmp_path.chmod(0o644)
        os.replace(tmp_path, destination)
    finally:
        tmp_path.unlink(missing_ok=True)
    print(f"N={n}: {qmax} columns", flush=True)


if __name__ == "__main__":
    from summarize import summarize_all
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work) / "measure"
        compile_counter(binary)
        for target in TARGETS:
            make_columns(target, binary)
    summarize_all()
