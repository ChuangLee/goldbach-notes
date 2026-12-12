"""Compute the feedback orbit in program space. Jump to a tick without visiting earlier ticks."""
from math import lcm
from pathlib import Path
import json
import sys

from moves import HERE, apply, broadcast, combine, inputs, observe, product, reduce_word, save, tick


def learn(origin, kernel):
    # On a fixed pair of low halves the two moving parts multiply beyond
    # the cutoff. Append a constant coordinate for the affine feedback.
    dim = len(kernel)
    state = 0
    table, history = {}, []
    for i in range(dim+2):
        v, word = reduce_word(table, state | (1 << dim), 1 << i)
        if not v:
            return word, history
        table[v.bit_length()-1] = v, word
        history.append(state)
        state ^= broadcast(apply(origin, combine(state, kernel)), dim)
    raise ValueError('no return')


def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def gcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def power(k, rule):
    if k < 0:
        raise ValueError('negative tick')
    u, z = 1, 2
    while k:
        if k & 1:
            u = rem(product(u, z, rule.bit_length()*2), rule)
        z = rem(product(z, z, rule.bit_length()*2), rule)
        k >>= 1
    return u


def factors(n):
    i = 2
    while i*i <= n:
        if n % i == 0:
            yield i
            while n % i == 0:
                n //= i
        i += 1
    if n > 1:
        yield n


def exact_div(x, d):
    quotient = 0
    while x.bit_length() >= d.bit_length():
        shift = x.bit_length()-d.bit_length()
        x ^= d << shift
        quotient |= 1 << shift
    assert x == 0
    return quotient


def timing(rule):
    warm = (rule & -rule).bit_length()-1
    tail = rule >> warm
    # Strip all irreducible factors of the next degree as a group.
    # The power of two in the initial multiple covers repeated factors.
    limit = 1 << (tail.bit_length()-2).bit_length()
    left = tail
    for i in range(1, tail.bit_length()):
        if left == 1:
            break
        group = gcd(power(1 << i, left) ^ 2, left)
        if group == 1:
            continue
        limit = lcm(limit, (1 << i)-1)
        while group != 1:
            left = exact_div(left, group)
            group = gcd(group, left)
    assert left == 1
    assert power(limit, tail) == 1
    for p in factors(limit):
        while limit % p == 0 and power(limit//p, tail) == 1:
            limit //= p
    return warm, limit


def load(src):
    machine, worlds = [json.loads((src/name).read_text()) for name in ('machine.json', 'worlds.json')]
    kernel = [int(v, 16) for v in machine['kernel']]
    sync = [int(v, 16) for v in worlds['sync']]
    return kernel, sync


def at(n, rule, history, kernel, worlds):
    state = combine(power(n, rule), history)
    key = combine(state, kernel)
    return state, [apply(world, key) for world in worlds]


def record(src):
    kernel, sync = load(src)
    frames = [inputs(), sync]
    rule, hist = learn(frames[0], kernel)
    warm, period = timing(rule)
    primes = list(factors(period))
    assert power(warm+period, rule) == 1 << warm
    assert all(power(warm+period//p, rule) != 1 << warm for p in primes)
    samples = []
    for n in (0, 1, warm, 10**12, warm+period//2, warm+period):
        state, pair = at(n, rule, hist, kernel, frames)
        _, nxt = at(n+1, rule, hist, kernel, frames)
        voices = []
        for old, world, expected in zip(frames, pair, nxt):
            actual, voice = tick(world, kernel)
            assert actual == expected
            assert list(map(observe, old)) == list(map(observe, world))
            voices.append(voice)
        assert voices[0] == voices[1]
        samples.append(dict(t=str(n), state=hex(state), voice=hex(voices[0]),
                            weights=[[x.bit_count() for x in p] for p in pair]))
    return dict(rule=hex(rule), start=warm, period=str(period), factors=primes,
                path=list(map(hex, hist)), samples=samples)


def materialize(t):
    kernel, sync = load(HERE)
    header = json.loads((HERE/'clock.json').read_text())
    state, (a, b) = at(t, int(header['rule'], 16), [int(s, 16) for s in header['path']],
                       kernel, [inputs(), sync])
    return dict(t=str(t), state=hex(state), voice=hex(broadcast(a, len(kernel))),
                source=list(map(hex, a)), sync=list(map(hex, b)))


if __name__ == '__main__':
    if sys.argv[1] == 'build':
        root = Path(sys.argv[2])
        data = record(root)
        save(root/'clock.json', data)
        print(data['rule'], data['start'], data['period'])
    else:
        print(json.dumps(materialize(int(sys.argv[1])), separators=(',', ':')))
