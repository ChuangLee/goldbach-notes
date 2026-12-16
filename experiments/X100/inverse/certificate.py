#!/usr/bin/env python3
"""Rational box proof for §10.  No floating point, no external packages."""
from fractions import Fraction as F
import json


def certify():
    visits = 0
    leaves = {"infeasible": 0, "strict": 0}
    max_depth = 0
    slack = F(1, 1000)

    def visit(box, cap, depth):
        nonlocal visits, max_depth
        visits += 1
        max_depth = max(max_depth, depth)
        assert depth < 80, (box, cap)
        (lo_l, hi_l), (lo_z, hi_z), (lo_s, hi_s) = box
        lo_p = 1 / (4 * hi_l * hi_z)
        lo_q = lo_l / (2 * hi_z)
        hi_q = hi_l / (2 * lo_z)
        lo_a = lo_p + lo_q
        hi_y = 2 - lo_a
        lo_s = max(lo_s, lo_z)
        hi_s = min(hi_s, hi_y)
        if (lo_s > hi_s or hi_y <= 0 or
                lo_z > hi_y - 1 / (4 * hi_l * hi_y)):
            leaves["infeasible"] += 1
            return
        hi_k = max(cap, 2 - 1 / (4 * hi_l * hi_s) - 2 * lo_a
                   + max(0, 1 - lo_s))
        if (hi_q < 1 and cap + slack < lo_z and hi_k < lo_s and
                hi_k - lo_p < cap - slack and
                2 * hi_k - lo_p - lo_q * (lo_s + hi_k) / 2 < cap - slack and
                (lo_s > 1 or 2 * hi_k + 2 - 2 * lo_s - lo_a < cap - slack)):
            leaves["strict"] += 1
            return
        box = [(lo_l, hi_l), (lo_z, hi_z), (lo_s, hi_s)]
        axis = max(range(3), key=lambda i: box[i][1] - box[i][0])
        left, right = box[axis]
        mid = (left + right) / 2
        assert left < mid < right
        box[axis] = (left, mid)
        visit(box, cap, depth + 1)
        box[axis] = (mid, right)
        visit(box, cap, depth + 1)

    base = [(F(1, 16), F(8)), (F(1, 4), F(2)), (F(1, 4), F(2))]
    for lower, upper, cap in ((F(1, 4), F(1), F(3, 10)),
                              (F(1), F(2), F(11, 20))):
        start = base.copy()
        start[1] = (lower, upper)
        visit(start, cap, 0)
    assert visits == 2 * sum(leaves.values()) - 2
    return dict(slack=str(slack), visits=visits, max_depth=max_depth,
                leaves=leaves, status="proved by rational bisection")


if __name__ == "__main__":
    print(json.dumps(certify(), ensure_ascii=False, indent=2, sort_keys=True))
