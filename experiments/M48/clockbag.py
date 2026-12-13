"""Anonymous clock. Flip every destination reached by an odd number of pairs."""
from collections import Counter
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M47'))
import machine as old

P = old.PERIOD


def swap(x):
    # A transposition on one CRT coordinate. Fix 0 and N mod 7.
    d = P//7
    return (x + d*pow(d, -1, 7)*((x % 7 == 3)-(x % 7 == 4))) % P


def rotate(z, i, p):
    i %= p
    return ((z << i) & ((1 << p)-1)) | (z >> (p-i))


def advance(z, p=P):
    # Each lit ordered pair (x,y) writes to 2*y-x. Include x=y.
    sites = [i for i in range(p) if z >> i & 1]
    reflected = sum(1 << (-i % p) for i in sites)
    out = 0
    for j in sites:
        out ^= rotate(reflected, 2*j, p)
    return out


def triples(z, p=P):
    # Every start, every nonzero step, including nonunits.
    return sum((z & rotate(z, j, p) & rotate(z, 2*j, p)).bit_count()
               for j in range(1, p))


def masses(rows, weights):
    out = Counter()
    for tags, w in zip(rows, weights, strict=True):
        for key in tags:
            out[key] += w
    return out


def load(path, n):
    data = path.read_bytes()
    assert len(data) == 3*n and max(data) <= 2
    return tuple(data[i:i+n] for i in range(0, len(data), n))


def run(path):
    ms, rows, _, score, delta = old.sample()
    n = len(ms)
    assert sum(score) == 579
    a, b, c = weights = load(path, n)
    count = masses(rows, a)
    assert count == masses(rows, b) == masses(rows, c)
    real = masses(rows, [1]*n)
    keys = {i for row in rows for i in row[:-2]}
    assert all(count[i] == real[i] for i in keys)
    least = old.sieve(old.N)
    pulses = [e for _, e, _ in old.fiber(old.N, least, old.book(old.N, least), old.RULE)]
    packets = [[sum(x*w for x, w in zip(col, world)) for col in zip(*pulses)]
               for world in weights]
    assert all(q[:5] == [6541, 1790, 4396, 10, 333] for q in packets)
    scores = [sum(x*w for x, w in zip(score, world)) for world in weights]
    assert scores[0] > 0 > max(scores[1:])
    assert old.table([swap(x) for x in ms], a, P) == old.table(ms, b, P)
    assert old.table(ms, a, P) == old.table(ms, c, P)

    gate, shifts = max(old.dictionary(ms, delta), key=lambda r: r[0]['energy'])
    ids = [h//2 for h in shifts]
    clocks = []
    bits = []
    for w in (*weights, [1]*n):
        vals = old.transform(ms, w, shifts, gate['code'])
        clocks.append(dict(zip(ids, vals)))
        bits.append(sum((v & 1) << i for i, v in zip(ids, vals)))
    l, r, u, _ = clocks
    unit = bits.pop()
    assert Counter(l.values()) == Counter(r.values()) and l == u
    assert all(l[i] == r[swap(-2*i)*(-pow(2, -1, P)) % P] for i in l)
    trip = [triples(z) for z in bits]
    assert trip[0] != trip[1]
    flights = [advance(z) for z in bits]
    assert flights[0] == flights[2]
    assert flights[0].bit_count() != flights[1].bit_count()
    # Independent relabellings of start and direction.
    for z, out, (step, origin) in zip(bits, flights, [(2, 3), (17, 89), (-1, 8)]):
        def rename(word):
            return sum(1 << ((step*i+origin) % P) for i in range(P) if word >> i & 1)
        assert advance(rename(z)) == rename(out)
    return dict(N=old.N, period=P, rows=n, divisor_counts=len(keys),
                margins_changed=sum(real[i] != count[i] for i in real),
                packets=packets, score=scores, gate=gate['word'],
                erased=sorted(set(range(P))-set(ids)),
                distinct_values=len(set(l.values())), mismatches=sum(l[i]!=r[i] for i in l),
                unit=dict(score=sum(score), before=unit.bit_count(),
                          triples=triples(unit), after=advance(unit).bit_count()),
                triples=trip, before=[x.bit_count() for x in bits], after=[x.bit_count() for x in flights],
                changed_AC=sum(x!=y for x, y in zip(a, c)))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Replay requires assertions enabled')
    print(json.dumps(run(HERE/'trio.bin'), separators=(',', ':')))
