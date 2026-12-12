"""Only directed D letters can be executed. Only their unoriented faces touch."""
from collections import Counter, defaultdict, deque
from pathlib import Path
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M15'))
from planes import run


def get(path):
    return json.loads((HERE.parent/path).read_text())


def save(path, data):
    path.write_text(json.dumps(data, separators=(',', ':'))+'\n')


def fuse(dest, n, label, size, extra):
    initial = get(f'M15/packet{n}.json')['ops'][:-1]
    for i, world in enumerate(get(f'M16/fork{n}.json')['worlds']):
        _, d, history = run(size, initial+[world['join']]+extra[i])
        assert history[-1][-1] == 0
        _, ids = np.unique(d, return_inverse=True)
        np.save(dest/f'{label}{i}', ids.reshape(d.shape).astype(np.int32))
        print(label, i, size, history[-1], flush=True)


class Plane:
    def __init__(self, d):
        # In M15 each diagonal entry had its own name. Merge the empty moves.
        self.d = d
        self.zero = int(d[0, 0])
        np.fill_diagonal(d, self.zero)
        rev = np.full(int(d.max())+1, -1, np.int32)
        rev[d] = d.T
        self.face = np.minimum(rev, np.arange(len(rev), dtype=np.int32))

    def op(self, i, j):
        # All paths x -> y -> z whose first arc has the name of (i,j).
        # A whole second-letter class can be acted on through any such path.
        d = self.d
        x, y = np.where(d == d[i, j])
        trans = np.full(len(self.face), -1, np.int32)
        trans[d[y]] = d[x]
        assert np.all(trans[d[y]] == d[x])
        return trans


def load(dest, label):
    return [Plane(np.load(dest/f'{label}{k}.npy')) for k in (0, 1)]


def fold(planes, word):
    return tuple(int(q.face[x]) for q, x in zip(planes, word))


def cells(planes):
    x, y = np.triu_indices(len(planes[0].d), 1)
    a, b = [q.face[q.d[x, y]] for q in planes]
    key, count = np.unique((a.astype(np.int64) << 32) + b, return_counts=True)
    return Counter({(int(k) >> 32, int(k) & 0xffffffff): int(m) for k, m in zip(key, count)})


def orbit(planes, seed, moves):
    # No calls to fuse here. A new state is two letter names, never a new port.
    ops = [[q.op(i, j) for q in planes] for move in moves for i, j in (move, move[::-1])]
    queue = deque([seed])
    seen = {seed}
    while queue:
        current = queue.popleft()
        for op in ops:
            nxt = tuple(int(t[x]) for x, t in zip(current, op))
            if -1 not in nxt and nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
    return {fold(planes, w) for w in seen}


def clock(edges, seed):
    # Keep A and B in disjoint namespaces even for coincident integer labels.
    graph = defaultdict(list)
    for x, y in edges:
        graph[x].append(~y)
        graph[~y].append(x)
    q = deque([seed[0], ~seed[1]])
    time = {v: 0 for v in q}
    while q:
        v = q.popleft()
        for w in graph[v]:
            if w not in time:
                time[w] = time[v]+1
                q.append(w)
    return time


def tick(time, edge):
    x, y = edge
    return 1+min(time[x], time[~y]) if x in time else -1


def action_read(trans, labels):
    return np.where(labels < 0, -1, trans[labels])
