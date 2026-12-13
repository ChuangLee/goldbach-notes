"""Opaque machines. Each request consists of a side and alternative whole paths."""
from itertools import combinations
from fault import bits


def live(paths, inventory):
    return any(mask & inventory == mask for mask in paths)


def recruit(full, initial, contracts, limit):
    # Transfers are simultaneous. A search branch commits each site at most once.
    seen, settled = set(), set()

    def repair(change):
        if change in seen:
            return
        seen.add(change)
        best = None
        for side, paths in contracts:
            held = initial ^ change ^ (full if side else 0)
            if live(paths, held):
                continue
            needs = {p & ~held for p in paths if not p & change & ~held
                     and (change | (p & ~held)).bit_count() <= limit}
            if not needs:
                return
            if best is None or len(needs) < len(best):
                best = needs
        if best is None:
            settled.add(change)
        else:
            for d in sorted(best):
                repair(change | d)

    for first in bits(full):
        repair(first)
    atoms = []
    for d in sorted(settled, key=lambda w: (w.bit_count(), w)):
        if not any(d & a == a for a in atoms):
            atoms.append(d)
    return atoms


def colour(full, size, must, banned):
    """Return allocations meeting every request. Each ban is on side zero."""
    seen = set()
    right_size = full.bit_count()-size

    def solve(left, right):
        if (left, right) in seen:
            return
        seen.add((left, right))
        if left.bit_count() > size:
            return
        # A forbidden pair with one end on the left sends its mate to the right.
        for pair in banned:
            if pair & left == pair:
                return
            if pair & left:
                right |= pair & ~left
        if right.bit_count() > right_size:
            return
        if left.bit_count() == size:
            right = full ^ left
        if right.bit_count() == right_size:
            left = full ^ right
        best = None
        for side, paths in must:
            have, other = (right, left) if side else (left, right)
            if live(paths, have):
                continue
            options = {p & ~have for p in paths if not p & other}
            if not options:
                return
            if best is None or len(options) < len(best):
                best, arm = options, side
                if len(best) == 1:
                    break
        if best is not None:
            for d in sorted(best):
                if arm:
                    yield from solve(left, right | d)
                else:
                    yield from solve(left | d, right)
            return
        for extra in combinations(bits(full ^ left ^ right), size-left.bit_count()):
            x = left | sum(extra)
            if not live(banned, x):
                yield x

    yield from solve(0, 0)
