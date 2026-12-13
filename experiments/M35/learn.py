"""No stride, address, density, or world name crosses the query boundary."""
from itertools import product


def partition(hear, cards, depth):
    # A card names a row by the suffixes that erase the order effect.
    failed = [a for a in cards if not hear((a,)*(depth+1))]
    if not failed:
        return None
    rows = {}
    for a in cards:
        row = tuple(b for b in cards if not hear((a,)*depth+(b,)))
        rows.setdefault(row, []).append(a)
    if () not in rows or any(k and list(k) != v for k, v in rows.items()):
        return None
    return [rows.pop(())] + list(rows.values())


def compose(hear, groups, depth):
    # In a context still live before the last card, did appending it kill the signal?
    # Use up to four anonymous spellings of each class, stopping at the first hit.
    def live(a, b, c):
        return any(hear((i,)*depth+(j, k))
                   for i, j, k in product(groups[a][:4], groups[b][:4], groups[c][:4]))

    size = len(groups)
    cells = {}
    for b in range(size):
        for c in range(b, size):
            lost = [a for a in range(1, size)
                    if (a != b and not live(a, b, c)) or (a != c and not live(a, c, b))]
            if len(lost) > 1:
                return None
            cells[b, c] = cells[c, b] = lost[0] if lost else 0
    return [[cells[b, c] for c in range(size)] for b in range(size)]


def learn(hear, cards):
    layers = []
    for depth in range(1, 6):
        groups = partition(hear, cards, depth)
        if groups is None:
            continue
        table = compose(hear, groups, depth)
        if table is None:
            continue
        layers.append(dict(depth=depth, groups=groups, table=table))
        cards = groups[0]
    return layers
