"""Two controls for X130. Standard library only, JSON on stdout."""
import json
from math import exp, fsum, isqrt, log


def sieve(limit):
    bits = bytearray(b'\x01')*(limit + 1)
    bits[:2] = b'\x00\x00'
    for p in range(2, isqrt(limit)+1):
        if bits[p]:
            bits[p*p::p] = b'\x00' * (1+(limit-p*p)//p)
    return bits


def displays(p, a):
    """F = {-1,-1/2,0,1/2,1}, W = 6. The centre is composite."""
    assert not p[a]
    examples, counts = {}, {}
    lo = 3*a//4
    for d in range(12*(lo//12+1), (7*a+7)//8, 12):
        points = [a+r*(d//2) for r in (-2, -1, 0, 1, 2)]
        word = ''.join(str(p[x]) for x in points)
        examples.setdefault(word, [d, points])
        counts[word] = counts.get(word, 0)+1
        assert all((x-a) % 6 == 0 for x in points)
    macro = [e for e in range((a+7)//8, a//3+1) if p[a-e] and p[a+e]]
    return dict(a=a, counts=counts, first=examples, macro=len(macro),
                e_sample=macro[:3])


def witnesses(p):
    def first(lo):
        for a in range(lo+(5-lo)%6, lo+600, 6):
            if not p[a]:
                u = displays(p, a)
                if len(u['counts']) == 16:
                    v = displays(p, a+1)
                    assert set(v['counts']) == {'00000'} and min(u['macro'], v['macro'])
                    return {'unit_mod_6': u, 'zero_mod_6': v}
        raise AssertionError('No complete table in the declared window')
    return [first(100000), first(280000)]


def logsum(options, a):
    """Variational formula, with multiplicities recorded as their logs."""
    scores = [count+value/a for count, value in options]
    high = max(scores)
    return a * (high + log(fsum(exp(x-high) for x in scores)))


def entropy(n, mode):
    # All levels have the same size in the three trees. Every side branch
    # outside a block has just one child thereafter. One infinite spine.
    if mode == 'regular':
        return log(2)*fsum(1/i for i in range(1, n+1))
    births = {}
    if mode == 'blocks':
        start = 2
        while start <= n:
            births[start] = min(start**2, n)
            start = start**2 + 1
    spine = 0.0
    transitions = {}
    # Start one finite regular subtree beside the spine. Single-file
    # children of the spine account for all additional width.
    active = 0
    end = 0
    for i in range(1, n+1):
        prev = 1 << (i*(i-1)//2)
        b = 1 << i
        new = prev * (b-1)
        options = []
        if i in births:
            assert not active
            end = births[i]
            active = 1
            new -= active
            # Descendant contribution in each regular subtree.
            rem = log(2)*fsum(1/k for k in range(i+1, end+1))
            options.append((log(active), rem))
        elif active:
            new -= active*(b-1)
            active *= b
        if i == end:
            active = 0
        assert new >= 0
        if new:
            options.append((log(new), 0.0))
        transitions[i] = options
    for i in range(n, 0, -1):
        spine = logsum([(0.0, spine)] + transitions[i], 1/i**2)
    return spine


def genealogy():
    rows = []
    for n in (1, 4, 25, 100, 256, 676):
        row = dict(depth=n, log2_width=n*(n+1)//2,
                   fixed_path_mean=round(fsum(1/i**2 for i in range(1, n+1)), 8))
        for mode in ('comb', 'blocks', 'regular'):
            row[mode] = round(entropy(n, mode), 8)
        rows.append(row)
    assert rows[-1]['comb'] < rows[-1]['blocks'] < rows[-1]['regular']
    return rows


if __name__ == '__main__':
    print(json.dumps({'charts': witnesses(sieve(600000)), 'entropy': genealogy()},
                     sort_keys=True, indent=2))
