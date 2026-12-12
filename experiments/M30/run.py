"""Close the loop through 4153. Retrieve a full state from a single bit stream."""
from itertools import islice
from pathlib import Path
import json
import sys

from grow import Dial, HERE, PREV, drop, measure, mix, pack, panels, ring, splice, units
from plane import letters, response, singlets
from echo import eliminate, read, reduce_word, save
from jump import factors, power, timing

axes = units[:60]


def orbit(start, step):
    table, path = {}, []
    word = start
    for i in range(len(axes)+1):
        pivot, rule = reduce_word(table, word, 1 << i)
        if not pivot:
            break
        table[pivot.bit_length()-1] = pivot, rule
        path.append(word)
        word = step(word)
    warm, period = timing(rule)
    assert warm == 0 and power(period, rule) == 1
    assert all(power(period//p, rule) != 1 for p in factors(period))
    return dict(span=len(path), rule=hex(rule), period=str(period)), path


def reverse(columns):
    basis, null = eliminate(columns)
    assert not null and len(basis) == len(axes)
    return [reduce_word(basis, bit)[1] for bit in axes]


def transmit(dial, sums, decoder):
    # Take the prefix M29 could not play. One fresh translated quartet per tick.
    tape = int.from_bytes((PREV/'pulse.bin').read_bytes(), 'little')
    failed, = [t for t in json.loads((PREV/'switch.json').read_text())['trials']
               if 'stopped_at' in t]
    for n in failed['flipped']:
        tape ^= 1 << (n//2-1)
    order = [n for n, *_ in islice(singlets(panels[0]), 60)]
    prefix = sum(((tape >> (n//2-1)) & 1) << j for j, n in enumerate(order))
    start = x = mix(prefix, decoder)
    stream, deltas = 0, []
    for t in range(120):
        delta = dial.translate(x)
        deltas.append(hex(delta))
        _, named, actions, bit = measure(delta, sums)
        values = [(named >> (2*j)) & 3 for j in range(len(sums))]
        out = [a[values[j-1]] for j, a in enumerate(actions)]
        stream |= (bit ^ (out[dial.hole] >> 1)) << t
        x = drop(pack(out), dial.hole) ^ (dial.high if bit else 0)
    assert stream == dial.listen(start, 120)[1] and stream % (1 << 60) == prefix
    return dict(order=order, prefix=hex(prefix), start=hex(start), next60=hex(stream >> 60),
                deltas=deltas, after=hex(x))


def repairs(dial, sums, target):
    desired = [target]*len(sums)
    found = []
    for j, n in enumerate(sums):
        for r in range(4):
            if r == target:
                continue
            edited = desired.copy()
            edited[j] = r
            if dial.unpack(drop(pack(edited), dial.hole)) == edited:
                found.append([n, r])
    return found


def run(data):
    k = Dial(data)
    start, sums = k.origin, data['sums']
    free = json.loads((HERE.parent/'M28/ring.json').read_text())['free']
    assert set(free) == set(data['hidden'])
    assert all({z ^ int(w, 16) for z in ring} == set(ring) for w in free)
    assert len({p for pairs in data['pairs'] for pair in pairs for p in pair}) == 124
    assert k.bridge == 1
    fixes = {str(j): repairs(k, sums, j) for j in (1, 2)}
    assert all(f == [[sums[k.hole], 3]] for f in fixes.values())

    def loose(x):
        return k.sweep(x, relay=False)

    raw = [loose(e) for e in axes]
    basis, (ghost,) = eliminate(raw)
    assert all(k.unpack(ghost)) and loose(start) == loose(start ^ ghost)
    low = [a ^ (k.high >> 1 if e & k.bridge else 0) for a, e in zip(raw, axes)]
    full = [k.sweep(e) for e in axes]
    undo = reverse(full)
    clocks = dict(loose=orbit(start, loose)[0],
                  backwards=orbit(start, lambda x: k.sweep(x, -1, False))[0])
    clocks['closed'], path = orbit(start, k.sweep)
    period, rule = int(clocks['closed']['period']), int(clocks['closed']['rule'], 16)

    def jump(t):
        return mix(power(t, rule), path)

    diff = [a ^ e for a, e in zip(full, axes)]
    fixed, = eliminate(diff)[1]
    invariant, = eliminate([read(i, diff) for i in axes])[1]
    assert jump(period//2) ^ start == fixed and k.sweep(fixed) == fixed
    offset = k.translate(start ^ fixed)
    other = letters([z ^ offset for z in ring])
    flipped = sorted(p for p, v in other.items() if panels[0][p] != v)
    bridge = splice['bridge']
    assert all((response(p) & (offset >> 1)).bit_count() & 1 for p in bridge)
    assert k.listen(fixed) == ((1 << 60)-1,)*2

    def hear(mask):
        return orbit(mask, lambda x: read(x, full))

    clocks['contact'], rows = hear(k.bridge)
    heard = int(clocks['contact']['period'])
    assert period == 3*heard
    trio = [jump(i*heard) for i in range(3)]
    silence = eliminate([read(e, rows) for e in axes])[1]
    assert len(silence) == 4 and all(not read(x ^ start, rows) for x in trio)
    affected = [n for j, n in enumerate(sums) if any(k.unpack(x)[j] for x in silence)]

    # Before dropping the forced position, listen to the high bit of its output.
    discarded = sum(e*(k.tick(e)[2] >> 1) for e in axes)
    clocks['mixed'], mixed = hear(k.bridge ^ discarded)
    assert clocks['mixed'] == clocks['closed']
    decoder = reverse([read(e, mixed) for e in axes])

    def sample(x):
        # Re-enter M25 through the four addresses, without using the compiled gates.
        shift = k.translate(x)
        raw_still, named, actions, bit = measure(shift, sums)
        values = k.unpack(x)
        assert pack(values) == named
        assert all(a == gate[v] for gate, v, a in zip(k.gates, values, actions))
        outputs = [a[values[j-1]] for j, a in enumerate(actions)]
        bare = drop(pack(outputs), k.hole)
        y = bare ^ (k.high if bit else 0)
        assert k.tick(x) == (y, bit, outputs[k.hole]) and mix(y, undo) == x
        assert y == mix(x, full) and bit == (x & 1)
        plain, fused = k.listen(x)
        assert mix(fused, decoder) == x
        return dict(state=hex(x), delta=hex(shift), raw=hex(raw_still),
                    contact=bit, discard=outputs[k.hole], loose=hex(bare), next=hex(y),
                    plain=hex(plain), fused=hex(fused))

    sheets = list(map(sample, trio))
    assert len({s['plain'] for s in sheets}) == 1
    assert len({s['fused'] for s in sheets}) == 3
    return dict(repair=fixes, ghost=hex(ghost), clocks=clocks,
                rank=dict(loose=len(basis), low=len(eliminate(low)[0]), high=len(full)),
                inverse=list(map(hex, undo)), half=hex(fixed), invariant=hex(invariant),
                complement=dict(delta=hex(offset), flipped=flipped, bridge=bridge),
                wire=dict(discarded=hex(discarded), blind=list(map(hex, silence)),
                          affected=affected, decode=list(map(hex, decoder))),
                transmit=transmit(k, sums, decoder),
                sheets=sheets, twin=sample(start ^ ghost), opposite=sample(start ^ fixed),
                probes=[sample(x) for x in [0, ghost, k.high >> 1, k.high]])


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    result = run(json.loads((folder/'dial.json').read_text()))
    save(folder/'run.json', result)
    print(result['rank'], 'ghost', result['ghost'], 'half', result['half'])
    print('blind', result['wire']['affected'], 'periods',
          {c: v['period'] for c, v in result['clocks'].items()})
    for row in result['sheets']:
        print(row['state'], row['plain'], row['fused'])
