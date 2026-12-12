"""M27 as an oracle. Only one bit per terminal orbit crosses the boundary."""
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'M27'))
from loom import HERE, FULL, W, address, orbit, save


def period(word):
    path, start, _ = orbit(address(FULL ^ word), 1)
    return len(path)-start


def record(dest):
    atoms = [int(p['least'], 16) for p in json.loads((HERE/'scatter.json').read_text())['products']]
    empty = period(0)
    seeds = sorted(x for x in atoms if x)
    assert all(x.bit_count() == 2 and x & 1 and period(x) != empty for x in seeds)
    shots = sorted({x | (1 << j) for x in seeds for j in range(W) if not x >> j & 1})
    bits = sum((period(x) != empty) << i for i, x in enumerate(shots))
    save(dest/'fates.json', dict(width=W, atoms=seeds, shots=shots, bits=hex(bits)))
    print('fires', len(shots), bits.bit_count())


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    if len(sys.argv) == 2:
        record(dest)
    elif sys.argv[2] == 'relay':
        probes = json.loads((dest/'latent.json').read_text())['tests']
        empty = period(0)
        save(dest/'echoes.json', [int(period(int(p['dark'], 16)) != empty) for p in probes])
    else:
        ask = json.loads((dest/'ask.json').read_text())['shot']
        save(dest/'reply.json', int(period(ask) != period(0)))
