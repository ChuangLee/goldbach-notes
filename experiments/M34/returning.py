"""Use eight sound tracks to generate a ninth query. Rebuild from sounds alone."""
from pathlib import Path
from struct import pack
import sys

from ear import (A, H, HERE, contact, cross, decode, lap, listen, load_banks,
                 shift, tick, tune, unpack_message, waves)
from build import assemble, encode, first, letters, message, weave
sys.path.insert(0, str(HERE.parent/'M33'))
from inherit import collect, unfold


def grow(sound):
    layout, tape = unpack_message(sound)
    width, cards, _ = collect(tape, layout)
    _, g = unfold(sorted(cards), width)
    return g, layout, tape, cards


def flip(letter, locked):
    # Reflect every odd slot except both ends of the first crossing.
    # Translation preserves the roles within each triangle, even across zero.
    turn = {shift(x, A-11+p): shift(x, A-11-p)
            for p in range(1, H, 2) if p not in locked for x in letter}
    assert len(turn) == 3*(H//2-len(locked))
    assert all(turn[y] == x for x, y in turn.items())
    return turn


def twin(actors, sound):
    g, _, _, _ = grow(sound)
    j, _, _, _, c = first(g)
    _, low = decode(listen(sound)[0])
    locked = set(low) | {H-p for p in low}
    turns = [flip(m, locked) for m in letters(j, c)]
    reflected = b''.join(encode({t.get(x, x): t.get(y, y) for x, y in bank.items()})
                         for pair in load_banks(actors) for bank, t in zip(pair, turns))
    return reflected, c


def ask(actors):
    sound = cross(actors)
    other, c = twin(actors, sound)
    assert actors != other and cross(other) == sound
    assert decode(tune(actors, 8)) == (8, [3, 5])
    assert decode(tune(other, 8)) == (8, [])
    u = load_banks(actors)[0][0]
    v = load_banks(other)[0][1]
    response = lap(tick(weave(c, H), contact(u, v)))
    return waves([response])


def receive(sound, answer):
    # No input from the original bit tables or the generating permutations.
    g, layout, tape, cards = grow(sound)
    _, low = decode(listen(sound)[0])
    reply, = listen(answer)
    size, sites = decode(reply)
    assert size == H and len(sites) == 1597 and set(low).isdisjoint(sites)
    primes = sorted(set(sites) | set(low) | {H-p for p in low})
    rebuilt, _ = assemble(g, primes, message(layout, tape))
    print('reply', len(reply), 'sites', len(primes), 'rebuilt', len(rebuilt))
    return dict(actors=rebuilt, carrier=tape,
                deck=b''.join(w.to_bytes(3, 'big') for w in sorted(cards)),
                blind=pack(f'<{len(g)}H', *g))


if __name__ == '__main__':
    folder = Path(sys.argv[2])
    if sys.argv[1] == 'ask':
        reply = ask((folder/'actors.bin').read_bytes())
        (folder/'answer.bin').write_bytes(reply)
    elif sys.argv[1] == 'receive':
        restored = receive((folder/'sound.bin').read_bytes(), (folder/'answer.bin').read_bytes())
        for name, data in restored.items():
            (folder/('copy-'+name+'.bin')).write_bytes(data)
    else:
        raise SystemExit('returning.py ask|receive FOLDER')
