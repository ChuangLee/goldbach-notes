"""Two orders of composition on anonymous incidence data.

A cell is one occupied (left port, right port) pair. A tap is an
anonymous binary column on cells. A stage lists two + and two - cells.
No sample locations, factor sizes or world scores are inputs.
"""
from collections import Counter, defaultdict
from itertools import combinations


def debt(taps, stage):
    a, b, c, d = (taps[i] for i in stage)
    pos, neg = Counter(a + b), Counter(c + d)
    return (tuple(sorted((pos-neg).elements())),
            tuple(sorted((neg-pos).elements())))


def turns(board):
    # Equal-port exchanges, modulo reversal. The first nonzero reply
    # chooses an orientation only for storage.
    by_left = defaultdict(dict)
    taps = []
    for i, (l, r, mask) in enumerate(board):
        assert r not in by_left[l]
        by_left[l][r] = i
        taps.append(mask)
    live, blocked = set(), defaultdict(list)
    for a, b in combinations(by_left.values(), 2):
        for x, y in combinations(a.keys() & b.keys(), 2):
            f = a[x], b[y], a[y], b[x]
            u, v = debt(taps, f)
            if not (u or v):
                live.update(f)
            elif u > v:
                blocked[u, v].append(f)
            else:
                blocked[v, u].append(f[2:]+f[:2])
    return live, blocked


def packets(live, blocked, *, remove=None, price=None):
    """Same terminal write -> postponable reports -> possible first stages.

    Pair disjoint stages with opposite reports. At least one cell has
    no move at all under immediate balancing. Equal endpoints deduplicate
    paths. The required negative cell is used only on the source board.
    """
    out = defaultdict(dict)
    for key, fs in blocked.items():
        if price is not None and sum(map(len, key)) != price:
            continue
        for f, g in combinations(fs, 2):
            if remove is not None and remove not in f and remove not in g:
                continue
            if not set(f).isdisjoint(g) or live.issuperset(f+g):
                continue
            for a, b in ((f, g), (g, f)):
                minus = tuple(sorted(a[2:]+b[:2]))
                if remove is not None and remove not in minus:
                    continue
                plus = tuple(sorted(a[:2]+b[2:]))
                out[plus, minus].setdefault(key, tuple(sorted(a)))
    return out


def learn(board, remove):
    live, blocked = turns(board)
    all_words = packets(live, blocked, remove=remove)
    # Prefer the most distinct intermediate reports at equal cost,
    # then the fewest unpaid taps. The output has no source cell ids.
    ranks = Counter()
    for paths in all_words.values():
        costs = Counter(sum(map(len, k)) for k in paths)
        ranks.update((ways, -price) for price, ways in costs.items())
    ways, neg_price = max(ranks)
    rule = dict(price=-neg_price, ways=ways)
    return dict(rule=rule, cells=len(board), locked=len(board)-len(live),
                endpoints=len(all_words), selected=ranks[ways, neg_price],
                histogram=sorted([[-j, i, count] for (i, j), count in ranks.items()]))


def compile_words(board, rule):
    live, blocked = turns(board)
    all_words = packets(live, blocked, price=rule['price'])
    return live, {k: v for k, v in all_words.items() if len(v) >= rule['ways']}


def meet(groups, columns):
    """Each column is a row change in integer ticks and a unit size.
    Pay one unit in each world. Return net permissions and common lifts.
    """
    net, common = set(), {}
    for cell, rows in enumerate(groups):
        for direction in (1, -1):
            if all(direction * sum(v[i] for i in rows) >= unit for v, unit in columns):
                net.add((direction, cell))
            lifts = [i for i in rows if all(direction*v[i] >= unit for v, unit in columns)]
            if lifts:
                common[direction, cell] = lifts
    return net, common


def slots(word):
    return [(sign, i) for sign, side in zip((1, -1), word) for i in side]


def allow(words, permit):
    return [word for word in words if all(slot in permit for slot in slots(word))]


def dispatch(packet, opening):
    """Reply with every closing mask that clears the taps in one pass."""
    full = (1 << len(packet['cells'])) - 1
    if opening not in packet['open']:
        raise ValueError('unknown opening')
    inverse = {k: -v for k, v in effect(packet, opening).items()}
    return [full ^ other for other in packet['open']
            if effect(packet, full ^ other) == inverse]


def effect(packet, mask):
    # Retain both signs, and discard zero entries.
    out = Counter()
    for j, cell in enumerate(packet['cells']):
        if mask & (1 << j):
            for d in cell['taps']:
                out[d] += cell['sign']
    return Counter({d: x for d, x in out.items() if x})


def repairs(words, groups, worlds):
    """All one-world, one-cell swaps that create a joint row realization.

    Such a swap preserves each individual list of allowed words. Intersect
    those lists before asking where the physical rows failed to meet.
    """
    own = {k: meet(groups, [column])[1] for k, column in worlds.items()}
    _, shared = meet(groups, list(worlds.values()))
    for word in words:
        required = slots(word)
        missing = [s for s in required if s not in shared]
        if len(missing) != 1 or not all(s in m for m in own.values() for s in required):
            continue
        s, = missing
        for name, m in own.items():
            other = set.intersection(*(set(v[s]) for k, v in own.items() if k != name))
            for i in m[s]:
                for j in sorted(other):
                    yield word, name, i, j
