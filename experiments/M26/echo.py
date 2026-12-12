"""An odd address selects old frames. Live prime pairs choose the next address."""
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent/'M25'))
from jump import load, power
from moves import HERE, apply, combine, eliminate, inputs, reduce_word, save, tick

clock = json.loads((HERE/'clock.json').read_text())
kernel, sync = load(HERE)
history = [int(x, 16) for x in clock['path']]
rule, warm = int(clock['rule'], 16), clock['start']
raw = inputs()
n = (rule >> warm).bit_length()-1
mask = (1 << n)-1
site = raw[0].bit_length()//2-1
axes = [1 << i for i in range(n)]
order = (1 << (n-1))-1


def worlds(z):
    assert 0 < z <= mask and z.bit_count() % 2
    key = combine(combine(z << warm, history), kernel)
    return apply(raw, key), apply(sync, key)


def capture(world, size):
    result = 0
    for i in range(size):
        result |= ((world[0] >> site) & 1) << i
        world, _ = tick(world, kernel)
    return result


trace = capture(worlds(1)[0], 2*n-1)
windows = [(trace >> i) & mask for i in range(n)]
frames = [worlds(x)[0] for x in axes]


def parity(x):
    return x.bit_count() & 1


def odd(x):
    return x ^ (1-parity(x))


def read(z, rows):
    return sum(parity(z & r) << i for i, r in enumerate(rows))


def solve(rows, bits):
    # Last row fixes the affine sheet. Earliest sample is the low bit.
    assert 0 <= bits < 1 << len(rows)
    cols = [read(x, rows+[mask]) for x in axes]
    base, null = eliminate(cols)
    rem, z = reduce_word(base, bits | (1 << len(rows)))
    assert not rem and not null
    return z


def diff(a, b):
    return [i ^ j for i, j in zip(a, b)]


def label(i):
    return 3*i + 1 + i%2 if i else 3


def pairs_for(j, target):
    port = {label(i): i for i in range(raw[j].bit_length()) if raw[j] >> i & 1}
    return [(a, port[target-p]) for p, a in port.items() if 2*p <= target and target-p in port]


def live(x, pairs):
    return sum(((x >> a) & (x >> b) & 1) << k for k, (a, b) in enumerate(pairs))


def gate_for(j, pairs):
    def wire(k):
        return sum(((w[j] >> k) & 1) << i for i, w in enumerate(frames))

    rows, gate = [], 0
    for a, b in pairs:
        left, right = wire(a), wire(b)
        assert left in (0, mask) or right in (0, mask) or left == right
        rows.append(left & right)
        gate ^= rows[-1]
    return rows, gate


def relation(step):
    base = {}
    v = mask ^ 1
    for k in range(n):
        w, code = reduce_word(base, v, 1 << k)
        if not w:
            return code
        base[w.bit_length()-1] = w, code
        v = combine(v, step)
    raise ValueError('missing return')


def build(j, target):
    pairs = pairs_for(j, target)
    rows, gate = gate_for(j, pairs)
    step = [odd(w ^ (mask if gate & x else 0)) for x, w in zip(axes, windows)]
    polynomial = relation(step)
    primes = [3, 715827883, 2147483647]
    assert order == primes[0]*primes[1]*primes[2]
    assert polynomial.bit_length() == n and power(order, polynomial) == 1
    assert all(power(order//p, polynomial) != 1 for p in primes)
    _, fixed = eliminate(diff(step, axes))
    anchor, = fixed
    assert parity(anchor)
    spatial, indices = [], []
    for i, r in enumerate(rows):
        if not eliminate([mask]+spatial+[r])[1]:
            spatial.append(r)
            indices.append(i)
    temporal = [gate]
    for _ in range(2*n-1):
        temporal.append(sum(parity(temporal[-1] & col) << i for i, col in enumerate(step)))
    code = raw[0] % (1 << (n-1))
    starts = {'prefix': solve(temporal[:n-1], code)}
    if len(spatial) == n-1:
        starts['echo'] = solve(diff(spatial, temporal), 0)
    runs = {}
    for name, z in starts.items():
        assert z != anchor
        before = read(z, rows)
        space = read(z, spatial)
        tape = read(z, temporal)
        if name == 'echo':
            assert space == tape % (1 << len(spatial))
        word = combine(z, windows)
        # Direct replay. Evaluate actual pairs every turn and run the selected
        # M25 receiver for the entire first window.
        y, emit = z, 0
        for k in range(len(temporal)):
            pair = worlds(y)
            lights = live(pair[0][j], pairs)
            assert lights == read(y, rows)
            bit = parity(lights)
            emit |= bit << k
            window = combine(y, windows) ^ (mask if bit else 0)
            if not k:
                assert capture(pair[bit], n) == window
            y = odd(window)
        assert tape == emit
        off = tape ^ (raw[0] % (1 << len(temporal)))
        runs[name] = dict(z=hex(z), alive=hex(before), count=before.bit_count(),
                          space=hex(space), time=hex(tape), raw_window=hex(word),
                          common=(off & -off).bit_length()-1 if off else len(temporal))
    print(target, len(pairs), rows.count(mask), len(spatial), hex(polynomial), runs)
    return dict(world=j, target=target, pairs=pairs, rows=list(map(hex, rows)), gate=hex(gate),
                step=list(map(hex, step)), rule=hex(polynomial), fixed=hex(anchor),
                space=indices, time=list(map(hex, temporal)), runs=runs)


def cross(source, target):
    # Single-shot decode. All 62 ticks run under the source law only.
    rows = [int(r, 16) for r in source['time'][:n-1]] + [mask]
    basis, null = eliminate(rows)
    assert not null
    keys = []
    for r in target['rows']:
        residual, key = reduce_word(basis, int(r, 16))
        assert not residual
        keys.append(key)
    z = int(target['runs']['echo']['z'], 16)
    start = z
    tape = 0
    for k in range(n-1):
        w = worlds(z)
        b = parity(live(w[0][source['world']], source['pairs']))
        tape |= b << k
        z = odd(capture(w[b], n))
    alive = read(tape | (1 << (n-1)), keys)
    assert alive == live(worlds(start)[0][target['world']], target['pairs'])
    print('cross', hex(tape), hex(alive))
    return dict(source=source['target'], target=target['target'], z=hex(start),
                tape=hex(tape), keys=list(map(hex, keys)), alive=hex(alive))


if __name__ == '__main__':
    data = dict(site=site, warm=warm, width=n, windows=list(map(hex, windows)),
                order=str(order), books=[build(1, 16006), build(1, 16416), build(0, 4174)])
    data['cross'] = cross(data['books'][2], data['books'][0])
    save(Path(sys.argv[1])/'echo.json', data)
