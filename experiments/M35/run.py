"""Infer operations, move a second support through them, then exchange two cards."""
from itertools import product
from pathlib import Path
from random import Random
import json
import sys

from learn import learn
from motion import Port, components, count, inventory, match, place, shuffled, sites, sources
from play import pack, unpack, play, transpose


def reverse(first, second):
    # Return the first opposite responses from a single adjacent transposition.
    for length in range(2, 11):
        words = {w: (first(w), second(w)) for w in product((0, 1), repeat=length)}
        for u, result in words.items():
            if result != (False, True):
                continue
            for i in range(length-1):
                v = u[:i] + (u[i+1], u[i]) + u[i+2:]
                if words[v] == (True, False):
                    return u, v
    raise ValueError('no crossing in the word budget')


def main(folder):
    n = 1 << 20
    p, l = sources(n)
    seeds = dict(prime=p, shuffled=shuffled(p, 35), liouville=l,
                 matched=place(p, l, [range(1, len(p))], 35))
    strides = list(range(1, 257))
    Random(15).shuffle(strides)
    cards = list(range(len(strides)))
    names = list(seeds)
    Random(35).shuffle(names)
    learned = {}
    for name in names:
        learned[name] = learn(Port(seeds[name], strides), cards)
        print(name, [(s['depth'], len(s['groups'])) for s in learned[name]], flush=True)
    winner, = [name for name in names if learned[name]]
    layers = learned[winner]
    final = layers[-1]['groups'][0]
    assert winner == 'prime' and len(final) == 2
    steps = [strides[tag] for tag in final]

    # No primality input to the allocation except the inventory per connected component.
    copy = place(p, l, components(len(p), steps), 35)
    words = reverse(Port(p, steps), Port(copy, steps))
    target, = {n+2*sum(steps[x] for x in w) for w in words}
    wanted = count(sites(p), target)
    before = count(sites(copy), target)
    other, edits = match(copy, l, steps, target, wanted)
    assert not (sites(p) & sites(other)) and sites(other) <= sites(l)
    assert inventory(other) == inventory(p)
    assert learn(Port(other, strides), cards) == layers
    assert reverse(Port(p, steps), Port(other, steps)) == words
    print('steps', steps, 'target', target, before, '->', wanted, 'moves', len(edits))

    moved, change = transpose(p, steps, *words)
    assert change[1] in sites(l)
    assert inventory(moved) == inventory(p) and count(sites(moved), target) == wanted
    assert learn(Port(moved, strides), cards) == layers
    old, new = Port(p, steps), Port(moved, steps)
    assert [old.hits(w) for w in words] == [new.hits(w) for w in reversed(words)]
    print('card exchange on the tape', change, flush=True)

    # Keep the words frozen while varying the allocation inside the same components.
    second = place(p, l, components(len(p), steps), 36)
    second, more = match(second, l, steps, target, wanted)
    assert learn(Port(second, strides), cards) == layers
    seeds['second'] = second
    rows = [p, other, moved]
    results = [[play(row, steps, w) for w in words] for row in rows]
    for row in rows:
        assert unpack(pack(row)) == row
    data = dict(N=n, cards=strides, layers=layers, final=final, strides=steps,
                words=[''.join(map(str, w)) for w in words],
                inventories={name: inventory(row) for name, row in seeds.items()},
                controls={name: [Port(row, steps).hits(w).bit_count() for w in words]
                          for name, row in seeds.items()},
                target=target, before=before, edits=edits, transpose=change,
                second_edits=len(more), results=results)
    print(data['words'], [[r['hits'] for r in pair] for pair in results])
    (folder/'orders.json').write_text(json.dumps(data, separators=(',', ':'))+'\n')
    (folder/'duet.bin').write_bytes(pack(p) + pack(other))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
