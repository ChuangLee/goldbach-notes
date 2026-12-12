"""Open the saved M27 states only after the new host is running."""
from pathlib import Path
import json
import sys
from host import Host, hear

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M26'))
from echo import combine, label, live, save, worlds


def compare(dest):
    data = json.loads((dest/'graft.json').read_text())
    host = Host(data)
    old = HERE.parent/'M27'
    long = json.loads((old/'loom.json').read_text())
    short = json.loads((old/'forks.json').read_text())
    base = json.loads((old.parent/'M26/echo.json').read_text())
    previous = {label(i) for b in base['books'] for pair in b['pairs'] for i in pair}
    fresh = {p for pair in data['primes'] for p in pair}
    assert not previous.intersection(fresh)
    assert all(sum(pair) == data['target'] for pair in data['primes'])
    masks = [int(m, 16) for m in data['encode']]
    back = [int(m, 16) for m in long['back']]

    def enter(x):
        return hear(combine(int(x, 16) | (1 << long['width']), back), masks)

    def check(cycle):
        # Read all new pairs directly from the large physical world.
        states = []
        for address, bank in cycle:
            z = int(address, 16)
            lights = live(worlds(z)[0][1], data['addresses'])
            assert lights == hear(z, masks)
            states.append((lights, bank))
        assert len(set(states)) == len(states)
        assert [host.step(*s) for s in states] == states[1:]+states[:1]
        return states

    ring = check(long['cycle'])
    routes = []
    for fork in short['forks']:
        wave = check([(z, 1) for z in fork['attractor']])
        for x in fork['seeds']:
            state = (enter(x), 0)
            for i in range(fork['entry']):
                state = host.step(*state)
                if i+1 == short['hit_round']:
                    assert state == (enter(fork['out'][0]), fork['out'][1])
            assert state == wave[0]
        routes.append(dict(inputs=[hex(enter(x)) for x in fork['seeds']],
                           pre=fork['entry'], entry=hex(wave[0][0]), period=len(wave)))
    result = dict(fresh=len(fresh), start=hex(ring[0][0]), bank=ring[0][1],
                  half=hex(ring[len(ring)//2][0]), period=len(ring), routes=routes)
    save(dest/'readback.json', result)
    print('replay', len(fresh), [len(ring)]+[r['period'] for r in routes])


if __name__ == '__main__':
    compare(Path(sys.argv[1]))
