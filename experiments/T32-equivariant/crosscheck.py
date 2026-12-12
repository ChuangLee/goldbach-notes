"""Compare saved CSVs to L17's direct loop and PARI's ideal factorization."""

import csv
import os
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent


def saved_counts(filename):
    with (HERE / filename).open(newline="", encoding="utf-8") as file:
        return {int(row["N"]): {key: int(value) for key, value in row.items()}
                for row in csv.DictReader(file)}


def quadratic():
    source = (HERE.parent / "L17-units" / "descent.c").read_text()
    display_filter = "if(N<=40 || N%500==0 || N==M) printf("
    assert source.count(display_filter) == 1
    with TemporaryDirectory(dir=HERE) as temp:
        binary = Path(temp) / "descent"
        # The only change to the original source is which completed rows get printed.
        run(["gcc", "-O2", "-x", "c", "-", "-lm", "-o", str(binary)],
            text=True, input=source.replace(display_filter, "printf("), check=True,
            env={**os.environ, "TMPDIR": temp})
        result = run([str(binary), "3000"], text=True, capture_output=True, check=True)
    expected = saved_counts("quadratic.csv")
    seen = set()
    for line in result.stdout.splitlines():
        if not line or not line[0].isdigit():
            continue
        n, ordered, rational, twisted_pairs, unordered, _, _ = map(int, line.split())
        row = expected[n]
        diagonal = 2*unordered-ordered
        assert (ordered, rational, diagonal, 2*twisted_pairs+diagonal, unordered) == (
            row["r"], row["sigma"], row["tau"], row["sigma_tau"], row["u"])
        seen.add(n)
    assert seen == set(range(4, 3001, 2)) == expected.keys()
    print("L17 and quadratic.csv: all counts matched on", len(seen), "targets")


def cubic():
    result = run(["gp", "-fq"], text=True, input=(HERE / "cubic_check.gp").read_text(),
                 capture_output=True, check=True)
    assert not result.stderr.strip(), result.stderr
    rows = list(csv.DictReader(result.stdout.splitlines()))
    assert [int(row["N"]) for row in rows] == list(range(4, 21, 2))
    expected = saved_counts("cubic.csv")
    for row in rows:
        assert int(row["r"]) == expected[int(row["N"])]["r"]
    print("PARI and cubic.csv: all counts matched on", len(rows), "targets")


if __name__ == "__main__":
    quadratic()
    cubic()
