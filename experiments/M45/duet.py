"""M45. One token is a simultaneous packet of reflection centres."""
from collections import Counter
import json
from pathlib import Path
import sys


class Material:
    def __init__(self, sites, gates):
        self.sites = frozenset(sites)
        self.gates = tuple(map(frozenset, gates))

    def emit(self, vacant):
        # Every still-uncovered row toggles its own addresses.
        out = set()
        for row in self.gates:
            if row <= vacant:
                out.symmetric_difference_update(row)
        return frozenset(out)

    def receive(self, other, packet):
        holes = set()
        for n in packet:
            holes.symmetric_difference_update(n-x for x in other if n-x in self.sites)
        return frozenset(holes)

    def act(self, other, packet):
        return self.emit(self.receive(other, packet))

    def export(self):
        return dict(sites=sorted(self.sites), gates=sorted(map(sorted, self.gates)))


def sums(state):
    a, b = state
    return Counter(x+y for x in a for y in b)


def advance(pair, state, packet=None):
    if packet is None:
        packet = [n for n, k in sums(state).items() if k % 2]
    return tuple(g.act(other, packet) for g, other in zip(pair, reversed(state)))


def difference(g, other, u, v):
    return g.act(other, [u]) ^ g.act(other, [v]) ^ g.act(other, [u, v])


def load(path):
    data = json.loads(Path(path).read_text())
    pair = tuple(Material(**raw) for raw in data['pair'])
    seeds = [tuple(map(frozenset, z)) for z in data['seeds']]
    return pair, seeds, data['letters']


if __name__ == '__main__':
    pair, seeds, _ = load(Path(__file__).with_suffix('.json'))
    for state in seeds:
        for token in sys.argv[1:]:
            packet = None if token == '*' else list(map(int, token.split('+')))
            state = advance(pair, state, packet)
        print(sorted(sums(state).items()))
