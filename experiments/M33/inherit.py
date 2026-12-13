"""Grow a new pair of rules from the unordered windows of a one-bit output."""
import json
from pathlib import Path
import struct
import sys

from exchange import pack
from loom import Clock, cycles, shared


def windows(step, bits):
    # Refinement ends at unique windows or when another tick separates no pair.
    words = bits[:]
    classes = len(set(bits))
    width = 1
    while True:
        words = [(b << width) | words[y] for b, y in zip(bits, step)]
        width += 1
        n = len(set(words))
        if n == len(bits) or n == classes:
            return width, words, classes
        classes = n


def stitch(deck, width):
    # The only information retained is the set of words, sorted first bit first.
    rank = {v: i for i, v in enumerate(deck)}
    links = [[], []]
    for v in deck:
        suffix = (v << 1) & ((1 << width)-1)
        options = [rank[x] for x in (suffix, suffix+1) if x in rank]
        assert options
        for j, dest in enumerate(links):
            chosen = ((v >> (width-1)) ^ j) if len(options) == 2 else 0
            dest.append(options[chosen])
    assert all(sorted(row) == list(range(len(deck))) for row in links)
    return links


def grow(links):
    # Exchange the chosen rule with the leading light. Keep the rank inside its half.
    # Continue with T W T, taking T in the new deck order.
    n = len(links[0])
    half = n//2
    out = []
    for world in range(2):
        for x in range(n):
            light, rank = divmod(x, half)
            head = world*half + rank
            w = links[light]
            out.append(light*n + (w[(head+1) % n]+1) % n)
    return out


def collect(tape, lengths):
    data = int.from_bytes(tape, 'little')
    at, step = 0, []
    for n in lengths:
        step.extend(at+(i+1) % n for i in range(n))
        at += n
    return windows(step, [(data >> i) & 1 for i in range(at)])


def first(folder):
    data = json.loads((folder/'carrier.json').read_text())
    width, cards, count = collect((folder/'carrier.bin').read_bytes(), data['lengths'])
    assert count == 1023 and width == 21
    deck = sorted(cards)
    (folder/'deck.bin').write_bytes(b''.join(x.to_bytes(3, 'big') for x in deck))
    links = stitch(deck, width)
    a, b = [i for i, v in enumerate(links[0]) if v != links[1][i]]
    beat = shared(*links)
    program = Clock(dict(W=links[0], beat=beat)).swaps([(a, b)])
    for i, w in enumerate(links):
        assert Clock(dict(W=w, beat=beat)).replace(program) == links[i ^ 1]

    # Restore external names only to record the twin from the physical experiment.
    w = data['step']
    _, originals, _ = windows(w, [i >> 9 for i in range(1024)])
    assert sorted(originals) == deck
    rank = {v: i for i, v in enumerate(deck)}
    assert all(links[0][rank[x]] == rank[originals[w[i]]] for i, x in enumerate(originals))
    twin = [originals.index(deck[links[0][i]]) for i in (a, b)]
    pack(folder/'second.json', dict(width=width, twin=twin, fork=[a, b],
                                    beat=beat, program=program,
                                    lengths=[list(map(len, cycles(v))) for v in links]))
    print('deck', width, twin, 'pulse', beat, 'hits', len(program)-1)


def unfold(deck, width):
    report = []
    while True:
        links = stitch(deck, width)
        step = grow(links)
        bits = [i//len(deck) for i in range(len(step))]
        layers = list(map(len, cycles(step)))
        width, words, prev = windows(step, bits)
        n = len(step)
        row = dict(n=n, cycles=layers, width=width, previous=prev, count=len(set(words)))
        report.append(row)
        print('layer', n, width, prev, row['count'])
        if row['count'] != n:
            seen = {}
            for i, x in enumerate(words):
                if x in seen:
                    twin = [seen[x], i]
                    break
                seen[x] = i
            assert all(step[j] == j and bits[j] == 1 for j in twin)
            # Take one extra T tick within the current rule, then resume.
            def probe(j):
                base = j-j % len(deck)
                x = base + ((j+1) % len(deck))
                out = []
                for _ in range(4):
                    out.append(bits[x])
                    x = step[x]
                return out
            row['twin'] = twin
            row['probe'] = list(map(probe, twin))
            assert row['probe'][0] != row['probe'][1]
            print('blind', twin, row['probe'])
            return report, step
        assert prev == n-1
        deck = sorted(words)


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    first(folder)
    raw = (folder/'deck.bin').read_bytes()
    cards = [int.from_bytes(raw[i:i+3], 'big') for i in range(0, len(raw), 3)]
    report, last = unfold(cards, 21)
    pack(folder/'lineage.json', report)
    (folder/'blind.bin').write_bytes(struct.pack(f'<{len(last)}H', *last))
