"""Use a periodic orbit as a word. Its phase selects a different product."""
from pathlib import Path
import json
import sys

from loom import DELAY, FULL, G, W, address, orbit, register, save


def build(dest):
    data = json.loads((dest/'forks.json').read_text())
    waves = [[FULL ^ register(int(v, 16)) for v in row['attractor']]
             for row in data['forks']]
    for w in waves:
        assert all(((x >> 1) | ((x & 1) << (W-1))) == y
                   for x, y in zip(w, w[1:]+w[:1]))
    # Keep the first hit of each of the two small outputs and of the long loop.
    products = []
    hits = set()
    for shift, right in enumerate(waves[1]):
        x = waves[0][0] ^ right
        path, pre, flips = orbit(address(FULL ^ x), 1)
        kernel = min(FULL ^ register(z) for z, _ in path[pre:])
        if kernel.bit_count() not in (0, 2) or kernel in hits:
            continue
        hits.add(kernel)
        products.append(dict(shift=shift, word=hex(x), pre=pre, period=len(path)-pre,
                             flips=flips, least=hex(kernel), entry=hex(path[pre][0])))
        if len(hits) == 3:
            break
    offsets = [j for j in range(1, W//2+1) if (G >> j) & (G >> (W-j)) & 1]
    assert hits == {0} | {1 | (1 << j) for j in offsets}
    assert offsets[0] == DELAY
    save(dest/'scatter.json', dict(inputs=[0, 1], offsets=offsets, products=products))
    print('collision', [(p['shift'], p['period'], p['least']) for p in products])


if __name__ == '__main__':
    build(Path(sys.argv[1]))
