"""Find a time when one moving site reads a requested word. All offsets are zero-based."""
from pathlib import Path
import json
import sys
from jump import at, factors, load, power, rem
from moves import eliminate, inputs, product, reduce_word, save, tick


def times(x, y, rule):
    return rem(product(x, y, rule.bit_length()*2), rule)


def raise_word(x, k, rule):
    value = 1
    while k:
        if k & 1:
            value = times(value, x, rule)
        x = times(x, x, rule)
        k >>= 1
    return value


def locate(z, rule, period):
    # This orbit has square-free order. Read a phase in each short projection.
    phase, span = 0, 1
    for prime in factors(period):
        h = period//prime
        target = raise_word(z, h, rule)
        gen = power(h, rule)
        y = 1
        for j in range(prime):
            if y == target:
                break
            y = times(y, gen, rule)
        else:
            return None
        phase += span*((j-phase)*pow(span, -1, prime) % prime)
        span *= prime
    assert span == period
    return phase if power(phase, rule) == z else None


def read_bits(word, taps, size):
    out = 0
    for s in taps:
        out ^= word >> s
    return out % (1 << size)


def catch(root):
    data = json.loads((root/'clock.json').read_text())
    kernel, sync = load(root)
    src = inputs()
    history = [int(v, 16) for v in data['path']]
    rule, warm, period = int(data['rule'], 16), data['start'], int(data['period'])
    tail = rule >> warm
    n = tail.bit_length()-1
    site = src[0].bit_length()//2 - 1
    assert (src[0] ^ sync[0]) >> site & 1
    target = src[0] % (1 << n)
    trace = 0
    world = at(warm, rule, history, kernel, [src])[1][0]
    for i in range(2*n+8):
        trace |= ((world[0] >> site) & 1) << i
        world, _ = tick(world, kernel)
    probes = []
    for taps in [[0]] + [[0, 1, j] for j in range(2, 9)]:
        cols = [read_bits(trace >> j, taps, n) for j in range(n)]
        base, _ = eliminate(cols)
        residue, phase_word = reduce_word(base, target)
        shift = None
        if not residue:
            shift = locate(phase_word, tail, period)
        probes.append(dict(taps=taps, rank=len(base), phase=None if shift is None else str(shift)))
        if shift is not None:
            break
    else:
        raise ValueError('request has no full-rank reader in this family')
    assert len(base) == n
    when = warm+shift
    # Jump once. Run the physical two-world feedback for the complete window.
    _, pair = at(when, rule, history, kernel, [src, sync])
    reads = [0, 0]
    for i in range(n+max(taps)):
        assert ((pair[0][0] ^ pair[1][0]) >> site) & 1
        for j, w in enumerate(pair):
            reads[j] |= ((w[0] >> site) & 1) << i
        (old, x), (new, y) = [tick(w, kernel) for w in pair]
        assert x == y
        pair = [old, new]
    answers = [read_bits(w, taps, n) for w in reads]
    assert answers == [target, target ^ ((1 << n)-1)]
    return dict(site=site, size=n, target=hex(target), probes=probes, t=str(when),
                reads=list(map(hex, reads)), answers=list(map(hex, answers)))


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    result = catch(dest)
    save(dest/'tap.json', result)
    print(result)
