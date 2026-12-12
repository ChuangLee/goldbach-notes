"""Compare saved, independently computed finite sums to the reference TSV columns."""

import csv
from decimal import Decimal
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8") as handle:
        yield from csv.DictReader((s for s in handle if not s.startswith("#")), delimiter="\t")


def main():
    here = Path(__file__).resolve().parent
    columns = {8000: "C(D/4)", 16000: "C(D/2)", 32000: "C(D)"}
    expected = {}
    for row in rows(here.parent / "T35-explicit" / "values.tsv"):
        for cutoff, column in columns.items():
            key = cutoff, int(row["k"]), row["layer"]
            value = Decimal(row[column])
            if expected.setdefault(key, value) != value:
                raise ValueError(f"window-dependent reference for {key}")
    errors = {}
    for row in rows(here / "recomputed.tsv"):
        key = int(row["D"]), int(row["k"]), row["layer"]
        if key[0] in columns:
            errors[key] = abs(Decimal(row["P4000000"]) - expected[key])
    assert len(errors) == 18
    worst = max(errors, key=errors.get)
    print(f"{len(errors)} comparisons; max absolute difference {errors[worst]} at {worst}")
    assert errors[worst] <= Decimal("0.0000005")


if __name__ == "__main__":
    main()
