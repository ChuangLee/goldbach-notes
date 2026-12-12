"""Recount observed energies with integer arithmetic and check the saved ranking."""
import csv
import gzip
import itertools
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def direct(indices):
    idx = np.sort(indices)
    idx -= idx[0]
    sums = np.zeros(2 * idx[-1] + 1, dtype=np.uint32)
    for j, a in enumerate(idx):
        # Indices within one slice are distinct. Count unordered off-diagonal pairs twice.
        sums[a + idx[j+1:]] += 2
    sums[2*idx] += 1
    assert int(sums.sum(dtype=np.uint64)) == len(idx)**2
    value = 0
    for start in range(0, len(sums), 500_000):
        part = sums[start:start+500_000].astype(np.int64)
        value += int(part @ part)
    return value


with (HERE/"energy.csv").open() as src:
    expected = {r["window"]: int(r["E2"]) for r in csv.DictReader(src) if r["model"] == "observed"}
counts = np.memmap(HERE.parent/"E1-structure-residual"/"counts.u32", dtype="<u4", mode="r")
with gzip.open(HERE/"selected.csv.gz", "rt") as src:
    for name, group in itertools.groupby(csv.DictReader(src), key=lambda r: r["window"]):
        rows = list(group)
        indices = np.array([int(row["N"])//2 for row in rows])
        assert all(int(row["N"]) % 2 == 0 for row in rows)
        assert np.array_equal(counts[indices], [int(row["r_ordered"]) for row in rows])
        keys = [(float(row["ratio_r_HL"]), int(row["N"])) for row in rows]
        assert keys == sorted(keys) and len(set(indices)) == len(indices)
        measured = direct(indices)
        assert measured == expected[name]
        print(f"{name} m={len(rows)} E2={measured} OK", flush=True)
