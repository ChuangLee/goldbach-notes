"""Optional synthesis. Replay checks the stored witness with integers only."""
from collections import defaultdict
from pathlib import Path
import sys

from run import SIZES, book, check_move, fiber, infer, sieve


def forge():
    import numpy as np
    from scipy.optimize import milp, Bounds, LinearConstraint
    from scipy.sparse import coo_matrix

    n = SIZES[0]
    least = sieve(max(SIZES))
    shapes = book(n, least)
    rule = infer([book(size, least) for size in SIZES])
    cells = defaultdict(list)
    for i, (columns, pulse, _) in enumerate(fiber(n, least, shapes, rule)):
        cells[columns, pulse[-1]].append(i)
    labels = {}
    rows, cols, cost = [], [], []
    for j, (columns, joint) in enumerate(cells):
        for key in columns:
            rows.append(labels.setdefault(key, len(labels)))
            cols.append(j)
        cost.append(-joint)
    mat = coo_matrix((np.ones(len(rows)), (rows, cols))).tocsc()
    counts = np.array(list(map(len, cells.values())))
    fixed = mat @ counts
    result = milp(cost, integrality=1, bounds=Bounds(0, 2*counts),
                  constraints=LinearConstraint(mat, fixed, fixed))
    if result.x is None:
        raise ValueError(result.message)
    raw = bytearray([1])*int(counts.sum())
    for indices, w in zip(cells.values(), result.x):
        delta = round(w)-len(indices)
        for i in indices[:abs(delta)]:
            raw[i] = 2 if delta > 0 else 0
    print(check_move(n, least, shapes, rule, raw))
    return raw


if __name__ == '__main__':
    Path(sys.argv[1]).write_bytes(forge())
