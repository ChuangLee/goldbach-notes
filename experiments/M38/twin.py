"""Two sheets of A's migration graph. A switch transposes two outgoing pointers."""
from collections import defaultdict
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'M37'))
from ports import board


def outcomes(arrows):
    # 0 unvisited, 1 path to a cycle, 2 path to the absorbing sentinel.
    state = bytearray(len(arrows))
    state[0] = 2
    for p in range(1, len(arrows)):
        if state[p]:
            continue
        q = p
        while state[q] == 0:
            state[q] = 1
            q = arrows[q]
        if state[q] == 2:
            q = p
            while state[q] == 1:
                state[q] = 2
                q = arrows[q]
    return state[1:]


def index(x):
    return 2*x-3


class Twin:
    def __init__(self, n, seed=38, rematch=False):
        choices, names, energy = board(n)
        rng = Random(seed)
        self.arrows = [0]
        ties = []
        for v, adj in choices.items():
            if not adj:
                self.arrows.extend((0, 0))
                continue
            if len(adj) > 1:
                a, b = rng.sample(adj, 2)
                ties.append(names[v])
            else:
                a = b = adj[0]
            self.arrows.extend((index(names[a]), index(names[b])+1))
        self.home = outcomes(self.arrows)
        self.ties = len(ties)
        # The two separate sheets cannot cross back except at that same switch.
        # Swapping two equally coloured starts preserves every outcome in isolation.
        self.sites = [x for x in ties if self.home[index(x)-1] == self.home[index(x)]]
        Random(seed+1).shuffle(self.sites)
        match = {x: x for x in self.sites}
        if rematch:
            # Preserve both sheet graphs. Change only who can trade arrows.
            groups = defaultdict(list)
            for x in self.sites:
                successor = (self.arrows[index(x)]+3)//2
                groups[energy[x], energy[successor], self.home[index(x)]].append(x)
            rng = Random(seed)
            for group in groups.values():
                order = group.copy()
                rng.shuffle(order)
                match.update(zip(group, order))
        self.partners = [match[x] for x in self.sites]

    def run(self, word):
        arrows = self.arrows.copy()
        while word:
            k = word.bit_length()-1
            word ^= 1 << k
            i = index(self.sites[k])
            j = index(self.partners[k])+1
            arrows[i], arrows[j] = arrows[j], arrows[i]
        return outcomes(arrows)

    def ask(self, word):
        return self.run(word) != self.home

    def response(self, word):
        return bytes(a != b for a, b in zip(self.run(word), self.home))
