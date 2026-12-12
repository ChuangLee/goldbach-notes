"""Verify the minimum-degree formula by exact ranks on small rational grids."""

from itertools import combinations, product
from math import gcd


def rational_rank(rows):
    """Fraction-free elimination, with row gcds to keep integers small."""
    pivots = {}
    for row in rows:
        for column in range(len(row)):
            value = row[column]
            if not value:
                continue
            if column not in pivots:
                pivots[column] = row
                break
            pivot_row = pivots[column]
            scale = pivot_row[column]
            row = [scale * u - value * v for u, v in zip(row, pivot_row)]
            common = gcd(*row)
            if common > 1:
                row = [v // common for v in row]
    return len(pivots)


def admits_witness(nodes, target, degree):
    m = len(nodes)
    # These monomials are independent on the full grid.
    basis = [(i, j) for i in range(m) for j in range(m) if i + j <= degree]
    rows = (
        [x**i * y**j for i, j in basis]
        for x, y in product(nodes, repeat=2)
        if x + y != target
    )
    return rational_rank(rows) < len(basis)


def main():
    total = 0
    matched = 0
    for m in range(1, 7):
        for nodes in combinations(range(6), m):
            for target in range(11):
                matches = sum(target - x in nodes for x in nodes)
                total += 1
                if matches:
                    degree = 2 * m - matches - 1
                    assert not admits_witness(nodes, target, degree - 1)
                    assert admits_witness(nodes, target, degree)
                    matched += 1
                else:
                    assert not admits_witness(nodes, target, 2 * m - 2)
    print(f"{total} grids/targets: {matched} with matches, {total - matched} without")


if __name__ == "__main__":
    main()
