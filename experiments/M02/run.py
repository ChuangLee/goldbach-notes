"""Replay bus #5–6. Standard library, exact integer convolutions for fresh worlds."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from mine import evaluate, mine
from split import decode, descend, machine, pair, stream, synthesize, taps, read_bits

HERE = Path(__file__).resolve().parent
FEED = HERE.parent / 'A01-feed' / 'H.jsonl'


def load():
    data = FEED.read_bytes()
    if sha256(data).hexdigest()[:16] != '31b9be12a4bd87ee':
        raise ValueError('A01 feed changed')
    return {n: [h[i:i+k] for i in range(0, len(h), k)]
            for n, k, h in map(json.loads, data.splitlines())}


def grades(high, random_odd=False):
    g = [0]*(high+1)
    if random_odd:
        rng = Random(761)
        for i in range(2, high+1):
            g[i] = rng.randrange(6) if i % 2 else g[i//2]+1
    else:
        for i in range(2, high+1):
            if not g[i]:
                k = i
                while k <= high:
                    for j in range(k, high+1, k):
                        g[j] += 1
                    k *= i
    return g


def generate(g):
    high, size = len(g)-1, max(g)+1
    # Digits at powers of 2^16. A coefficient counts fewer than high pairs.
    if high >= 65536:
        raise ValueError('increase digit width')
    channels = [bytearray(2*(high+1)) for _ in range(size)]
    for n in range(1, high+1):
        channels[g[n]][2*n] = 1
    polys = [int.from_bytes(c, 'little') for c in channels]
    tables = {n: [[0]*size for _ in range(size)] for n in range(4, high+1, 2)}
    for i, x in enumerate(polys):
        for j in range(i+1):
            v = (x*polys[j]).to_bytes(4*(high+1), 'little')
            for n, t in tables.items():
                t[i][j] = t[j][i] = v[2*n]+256*v[2*n+1]
    return tables


def truth(t):
    return [t[1][1], sum(x*(-1)**(i+j) for i, row in enumerate(t) for j, x in enumerate(row))]


def verify(tables, m, codec, g=None):
    bits = stream(tables, m, codec)
    states = decode(bits, codec)
    if g:
        for a in range(1, len(states)):
            assert m['output'][states[a]] == (int(g[a] == 1), (-1)**g[a])
    ns = range(4, len(states)+1, 2)
    errors = [abs(u-v) for n in ns for u, v in zip(pair(states, m, n), truth(tables[n]))]
    tape = {n: t[2][2] for n, t in tables.items()}
    tape[2] = 0  # The unit pair has grade (0,0).
    ds = range(4, (max(tables)+2)//4+1, 2)
    residual = [abs(descend(tape, n)-tables[n][1][1]) for n in ds]
    # One same-table affine reduction with width-independent pooling.
    pooled = [abs(n-3-sum(t[1][2:])-sum(sum(row[1:]) for row in t[2:])-t[1][1]) for n, t in tables.items()]
    measured = []
    for boundary in (False, True):
        outputs = read_bits(bits, taps(m, codec, boundary))
        mismatch = 0
        count = 0
        for n in range(4, len(outputs)+1, 2):
            y = [sum(outputs[a][k]*outputs[n-a][k] for a in range(1, n)) for k in (0, 1)]
            mismatch += int(y != truth(tables[n]))
            count += 1
        measured.append([count, mismatch])
    if any(errors) or any(residual) or measured[0][1]:
        raise ValueError('decoder mismatch')
    return dict(high=max(tables), two_tap=measured, bit_rows=len(ns), bit_error=max(errors),
                diagonal_rows=len(ds), diagonal_error=max(residual), pooled_error=max(pooled))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true')
    args = parser.parse_args()
    feed = load()
    local = mine(feed, [1, 2, 3, 5])
    single = mine(feed, [1])
    m = machine()
    code = synthesize(m)
    first = verify(feed, m, code)
    result = dict(local=local, single=single, observer=m, codec=code, feed=first)
    result['gates'] = [taps(m, code, boundary) for boundary in (False, True)]
    print('support', local['support'], single['support'], 'observer', m, code)
    print('feed', first)
    path = HERE / 'program.json'
    if args.quick:
        archive = json.loads(path.read_text())
        assert json.loads(json.dumps(result)) == {k: archive[k] for k in result}
        return
    for name, high in [('fresh', 16384), ('random_odd', 4096)]:
        g = grades(high, name == 'random_odd')
        tables = generate(g)
        if name == 'fresh':
            assert all([row[:13] for row in tables[n][:13]] == t for n, t in feed.items())
            tests = [(n, evaluate(tables, n, local['program'])-tables[n][1][1])
                     for n in range(820, high//5+1, 2)]
            failures = [(n, e) for n, e in tests if e]
            result['extrapolate'] = dict(rows=len(tests), errors=len(failures),
                                         first=failures[0], worst=max(abs(e) for n, e in failures))
            print('extrapolate', result['extrapolate'])
        result[name] = verify(tables, m, code, g)
        if name == 'fresh':
            if result[name]['two_tap'][1][1]:
                raise ValueError('unit gate failed in positive grades')
            tape = stream(tables, m, code)
            (HERE/'bits.txt').write_text(''.join(map(str, tape[1:]))+'\n')
        print(name, result[name])
    path.write_text(json.dumps(result, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    main()
