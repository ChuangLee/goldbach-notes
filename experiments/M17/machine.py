"""Each wire carries no symbol. Learn the local limits from one signed fragment."""
from collections import Counter
from itertools import combinations

SIGNS = '+-'


def graph(n, edges):
    g = [set() for _ in range(n)]
    for a, b in edges:
        assert a != b
        g[a].add(b)
        g[b].add(a)
    return [sorted(row) for row in g]


def learn(g, pulse):
    return {s: max(sum(pulse[j] == s for j in row)
                   for i, row in enumerate(g) if pulse[i] == s) for s in SIGNS}


def wave(g, limits, state, seeds):
    """Propagate maximal same-sign degrees. A rejected pulse returns None."""
    paint, plus, minus = (a.copy() for a in state)
    count = {'+': plus, '-': minus}
    stack = list(seeds)
    while stack:
        i, sign = stack.pop()
        if paint[i] == sign:
            continue
        if paint[i] != '.':
            return None
        paint[i] = sign
        cap = limits[sign]
        other = '-' if sign == '+' else '+'
        num = count[sign]
        if num[i] > cap:
            return None
        if num[i] == cap:
            stack.extend((j, other) for j in g[i] if paint[j] == '.')
        for j in g[i]:
            num[j] += 1
            if num[j] > cap:
                if paint[j] == sign:
                    return None
                if paint[j] == '.':
                    stack.append((j, other))
            elif num[j] == cap and paint[j] == sign:
                stack.extend((k, other) for k in g[j] if paint[k] == '.')
    return paint, plus, minus


def ignite(g, limits, seeds=()):
    # Probe one site at a time in both directions. Only retain the opposite
    # of a failed pulse. Every site in a round sees the same blank spaces.
    n = len(g)
    base = (['.']*n, [0]*n, [0]*n)
    if seeds:
        base = wave(g, limits, base, seeds)
        if base is None:
            return dict(field=None, rounds=[])
    rounds = []
    while True:
        forced = []
        for i, row in enumerate(g):
            if not row or base[0][i] != '.':
                continue
            for sign, other in zip(SIGNS, SIGNS[::-1]):
                if wave(g, limits, base, [(i, sign)]) is None:
                    forced.append((i, other))
        if not forced:
            return dict(field=''.join(base[0]), rounds=rounds)
        base = wave(g, limits, base, forced)
        if base is None:
            return dict(field=None, rounds=rounds, rejected=len(forced))
        rounds.append([len(forced), n-base[0].count('.')])


def buttons(g, field, sides=SIGNS):
    # Join two ports with the largest shared neighbourhood on each side.
    overlap = Counter(pair for row in g for pair in combinations(row, 2))
    def score(pair):
        i, j = pair
        return overlap[pair], len(g[i])+len(g[j]), pair
    return [max((pair for pair in overlap if field[pair[0]] == field[pair[1]] == s),
                key=score) for s in sides]


def collisions(a, b, joint):
    return [i for i, (x, y, z) in enumerate(zip(a, b, joint))
            if x == y == '.' and z != '.']


def play(machine, word):
    wires = list(machine['core'])
    wires.extend(machine['buttons'][key] for key in word)
    return ignite(graph(machine['n'], wires), machine['limits'])


if __name__ == '__main__':
    import json
    import sys
    from pathlib import Path
    m = json.loads(Path(sys.argv[1]).read_text())
    for word in sys.argv[2:]:
        r = play(m, word)
        s = r['field']
        print(json.dumps([word, None if s is None else len(s)-s.count('.'),
                          None if s is None else ''.join(s[i] for i in m['read']),
                          r['rounds']]))
