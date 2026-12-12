"""Pull a boundary operation out of the first two frames of M20."""
import json
from pathlib import Path
import sys

from splice import collision, gap, run

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M20'))
from grow import sample, pack
from read import variables, ways
from echo import both


def get(path):
    return json.loads((HERE.parent / path).read_text())


def measure():
    m, view, seed = map(get, ['M19/twins.json', 'M20/readout.json', 'M20/seed.json'])
    mark, stop = seed['mark'], seed['stop']
    initial = dict(seed['state'])
    lamps = [initial[mark], initial[both(seed['peer'])[mark]]]
    tables = []
    for step in view['steps'][:2]:
        _, key, reading, raw = sample(m, m['core'] + step['wires'])
        assert key == view['key']
        if tables:
            assert prev == raw
        prev = raw
        p = pack(*reading)

        def label(i):
            t = key[i]
            return p['ports'][t//2] ^ (t & 1)

        # Retain only the connected clauses containing the stop.
        active = {label(stop)//2}
        while True:
            rules = [r for r in p['forbid'] if any(x//2 in active for x in r)]
            if variables(rules) == active:
                break
            active = variables(rules)
        assert all(label(i)//2 in active for i in [mark, *lamps])

        def tile(k):
            result = []
            for row in (0, 1):
                for col in (0, 1):
                    pins = [label(stop) ^ (1-row), label(mark) ^ (1-col)]
                    pins.extend(map(label, lamps[:k]))
                    result.append(ways(tuple(sorted(rules + [(i ^ 1,) for i in pins]))))
            x, empty, y, z = result
            assert not empty
            return [x, y, z]

        tables.append([tile(k) for k in range(3)])
    c, a, d = tables[0]
    assert tables[1][0] == c and tables[1][2] == d
    tiles = dict(A=a, B=tables[1][1], C=c, D=d)
    book = dict(stop=stop, mark=mark, lamps=lamps, active=sorted(active),
                tiles=tiles, select=['DB', 'DA'], splice=collision(tiles))
    book['insert'] = {k: gap(book, k) for k in tiles}
    book['gain'] = book['insert']['A']
    print(tiles, book['splice'], run(tiles, book['splice'][0]), book['insert'])
    return book


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(json.dumps(measure(), separators=(',', ':'))+'\n')
