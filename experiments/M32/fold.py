"""Find an absent meeting, then compile the same rewrite for both time orders."""
from collections import Counter
from math import gcd
from pathlib import Path
import json
import sys

from loom import HERE, Clock, cycles, power, pulse, resonance, shared


def write(path, obj):
    path.write_text(json.dumps(obj, separators=(',', ':'))+'\n')


def read_tape(folder):
    bits = int.from_bytes((folder/'time.bin').read_bytes(), 'little')
    doubled = bits | (bits << (512*3))
    assert {doubled >> (3*i) & 511 for i in range(512)} == set(range(512))
    return [doubled >> (3*i) & 63 for i in range(512)]


def path(x, w, lights, actions):
    result = [lights[x]]
    for op in actions:
        x = w[x] if op == 'W' else (x+1) % len(w)
        result.append(lights[x])
    return tuple(result)


def contacts(rings, w, lights):
    a, b = rings[:2]
    step = gcd(len(a), len(b))
    words = [path(x, w, lights, 'WW') for x in range(len(w))]
    return [dict(word=words[x], positions=[x, y], ages=[i, j], phase=(i-j) % step)
            for i, x in enumerate(a) for j, y in enumerate(b) if words[x] == words[y]]


def compare(w, other, lights, probe):
    def reads(step):
        return Counter(path(x, step, lights, probe) for x in range(len(step)))

    a, b = reads(w), reads(other)
    return dict(unique=[len(a), len(b)], lost=sorted((a-b).elements()),
                gained=sorted((b-a).elements()))


def fold(folder):
    meta = json.loads((folder/'thread.json').read_text())
    index = meta['positions']
    src = json.loads((HERE.parent/'M31/wheel.json').read_text())
    rings = [[index[x] for x in ring] for ring in src]
    w = [None]*512
    for ring in rings:
        for i, x in enumerate(ring):
            w[x] = ring[(i+1) % len(ring)]

    lights = read_tape(folder)
    meetings = contacts(rings, w, lights)
    missing, = [m for m in meetings if m['phase']]
    a, b = missing['positions']
    goal = w.copy()
    goal[a], goal[b] = goal[b], goal[a]
    probes = {s: compare(w, goal, lights, s) for s in ('', 'W', 'WW', 'WWW', 'WWWW', 'TWT')}
    assert all(not probes['W'*i]['lost'] for i in range(4))
    assert len(probes['WWWW']['lost']) == len(probes['TWT']['lost']) == 2

    # A pulse found on the first machine still moves the intended pair on
    # the second machine. Count how many other positions it moves there.
    solo = resonance(w)
    wrong = power(pulse(goal, solo['W'], solo['T']), solo['repeat'])
    solo['afterMoved'] = sum(x != y for x, y in enumerate(wrong))
    single = Clock(dict(W=w, beat=solo))
    assert single.replace(single.swaps([(a, b)])) == goal
    assert [wrong[x] for x in solo['pair']] == solo['pair'][::-1]

    beat = shared(w, goal)
    c = Clock(dict(W=w, beat=beat))
    program = c.swaps([(a, b)])
    assert c.replace(program) == goal
    back = Clock(dict(W=goal, beat=beat))
    assert back.replace(program) == w
    assert c.evaluate(program) == [c.run(i, program) for i in range(512)]
    # Use the same compiler on a full permutation, not just one transposition.
    whole = c.compile(w)
    assert c.evaluate(whole) == back.evaluate(whole) == w
    assert all(back.run(i, whole) == w[i] for i in (0, a, b, *beat['pair']))
    write(folder/'clock.json', dict(W=w, beat=beat, program=program))
    write(folder/'rewrite.json', dict(meetings=meetings, before=list(map(len, cycles(w))),
          after=list(map(len, cycles(goal))), probes=probes, first=solo,
          path=c.route(a, b), compile_W=len(whole)-1))
    print('meetings', meetings)
    print('first', solo)
    print('shared', beat, 'hits', len(program)-1)
    print('probe', probes['TWT'])


if __name__ == '__main__':
    fold(Path(sys.argv[1]))
