"""Transfer the transposition to A's migration graph. Erase labels before choosing it."""
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
import sys


def board(n):
    # Same successor rule as x/rev/gen/R9/greedy.py. Keep all energy ties.
    factors = [[] for _ in range(n)]
    omega = [0]*n
    for p in range(2, n):
        if factors[p]:
            continue
        for x in range(p, n, p):
            factors[x].append(p)
        power = p
        while power < n:
            for x in range(power, n, power):
                omega[x] += 1
            power *= p
    energy = {x: omega[x]+omega[n-x]-2 for x in range(2, n-1)}
    ids = {x: object() for x in energy}
    choices = {}
    for x in ids:
        y = n-x
        adj = [x//p for p in factors[x] if x > p]
        adj += [n-y//p for p in factors[y] if y > p]
        best = min((energy[z] for z in adj), default=None)
        choices[ids[x]] = [ids[z] for z in sorted(adj) if energy[z] == best]
    return choices, {v: k for k, v in ids.items()}, energy


def walk(choices, x, override):
    path, seen = [], set()
    while x not in seen:
        seen.add(x)
        path.append(x)
        if not choices[x]:
            return path, None
        x = override.get(x, choices[x][0])
    return path, x


def flip(choices):
    # Only pointer equality, list order and termination are visible here.
    forks = defaultdict(list)
    for x, exits in choices.items():
        for pair in combinations(exits, 2):
            forks[pair].append(x)
    for (a, b), sources in forks.items():
        for x, y in combinations(sources, 2):
            left = walk(choices, x, {x: a, y: b})
            right = walk(choices, x, {x: b, y: a})
            if (left[1] is None) != (right[1] is None):
                return (x, y, a, b), left, right
    raise ValueError('no switch')


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    n = json.loads((folder/'trace.json').read_text())['cloud']['targets'][0]
    choices, names, energy = board(n)
    ports, left, right = flip(choices)
    keys = [names[v] for v in ports]
    paths = [dict(path=[names[v] for v in path], repeat=names.get(back))
             for path, back in (left, right)]
    x, y, a, b = ports
    first = {t for t in choices if walk(choices, t, {x: a, y: b})[1] is None}
    second = {t for t in choices if walk(choices, t, {x: b, y: a})[1] is None}
    result = dict(n=n, ports=keys, energy=[energy[k] for k in keys], walks=paths,
                  starts=len(choices), reached=[len(first), len(second)],
                  gained=len(second-first), lost=len(first-second))
    print(result)
    (folder/'ports.json').write_text(json.dumps(result, indent=2)+'\n')
