"""Exhaust the cells, including repeated common factors and pairs of prefix tests."""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import lcm, prod
import json

from check import prefix_cost, subsets


def table(fixed,axes,joint):
    assert max(fixed)<min(axes[0])
    assert all(max(a)<min(b) for a,b in zip(axes,axes[1:]))
    k = len(axes)
    cells = defaultdict(int)
    for bits in product((0,1),repeat=k):
        factors = fixed+[a[b] for a,b in zip(axes,bits)]
        # Quotient prefix is a tuple, so early termination is visible.
        options = sorted(set((r,d,rest[:r]) for d,rest in subsets(sorted(factors)) for r in range(k+1)))
        sign = (-1)**sum(bits)
        for test in combinations_with_replacement(options,joint):
            if sum(t[0] for t in test)<=k:
                cells[test] += sign
    best = [prod(fixed+sum(axes,[]))]*(k+1)
    for test,value in cells.items():
        if value:
            r = sum(t[0] for t in test)
            best[r] = min(best[r], lcm(*(t[1] for t in test)))
    first = [min(best[:r+1]) for r in range(k+1)]
    assert first==[prefix_cost(fixed,axes,r) for r in range(k+1)]
    return dict(fixed=fixed,axes=axes,queries=joint,cells=len(cells),first=first)


def audit():
    simple = [[5,7],[11,13],[17,19],[23,29],[31,37]]
    return [table([3,3],simple[:3],2),table([3,3,3],simple,1),
            table([3,11,127],[[1433,1429],[1531,1523],[1637,1747]],2)]


if __name__=='__main__':
    print(json.dumps(audit(),separators=(',',':')))
