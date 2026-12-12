"""Read a 63-pair display as the next M25 address, with no parity correction."""
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'M26'))
from echo import axes, eliminate, live, mask, read, reduce_word, save, worlds


def build(dest):
    data = json.loads((dest/'graft.json').read_text())
    rows = [int(x, 16) for x in data['encode']]
    columns = [read(x, rows) for x in axes]

    # Stop at the first dependent parity reader. Keep its whole relation.
    basis, readers = {}, []
    row = mask
    while True:
        w, code = reduce_word(basis, row, 1 << len(readers))
        if not w:
            break
        basis[w.bit_length()-1] = w, code
        readers.append(row)
        row = read(row, columns)
    assert code.bit_count() % 2 == 0
    space, free = eliminate([read(x, readers) for x in axes])
    rem, seed = reduce_word(space, (1 << len(readers))-1)
    assert not rem
    pool = {seed}
    for v in free:
        pool |= {x ^ v for x in pool}
    arcs = {}
    for x in pool:
        y = live(worlds(x)[0][1], data['addresses'])
        assert y == read(x, rows) and y in pool
        arcs[x] = y
    assert set(arcs.values()) == pool
    rings = []
    while pool:
        x = min(pool)
        chain = []
        while x in pool:
            pool.remove(x)
            chain.append(hex(x))
            x = arcs[x]
        assert hex(x) == chain[0]
        rings.append(chain)
    save(dest/'ring.json', dict(rank=len(readers), relation=hex(code),
                               free=list(map(hex, free)), rings=rings))
    print('self-feed', len(readers), rings)


if __name__ == '__main__':
    build(Path(sys.argv[1]))
