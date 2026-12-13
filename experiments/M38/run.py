"""Learn from a one-bit oracle, then open the sealed outcomes of selected words."""
import json
from pathlib import Path
import sys

from feel import (compile_table, discover, expand, letters, read_matrix, splice,
                  synthesize, unpack)
from twin import Twin


def extract(folder, name, n):
    world = Twin(n, rematch=name == 'cross')
    coords, calls = discover(len(world.sites), world.ask)
    tape = compile_table(coords, world.ask)
    (folder / (name+'.bin')).write_bytes(tape)
    roots, panels = synthesize(tape)
    joins = splice(tape)
    k, ask = unpack(tape)

    def decode(word):
        return sorted(world.sites[coords[j]] for j in letters(word))

    def read(word):
        result = world.response(expand(word, coords))
        assert bool(result.count(1)) == ask(word)
        return result

    def measure(states, probes):
        before = [read(w) for w in states]
        assert all(r == before[0] for r in before)
        # The whole response vector, not just its mass, is identical.
        return dict(states=[decode(w) for w in states],
                    changed=before[0].count(1), equal=True,
                    probes=[dict(key=decode(p), changed=[
                        read(w|p).count(1) for w in states]) for p in probes])

    report = dict(n=n, seed=38, starts=len(world.home), baseline_to_cycle=world.home.count(1),
                  forks=world.ties, quiet=len(world.sites), discovery_calls=calls,
                  tape_calls=1 << k, coordinates=coords, labels=[world.sites[i] for i in coords],
                  minimal=[decode(w) for w in roots])
    if name == 'cell':
        (states, probes), = panels
        digits = [p.bit_length()-1 for p in probes]
        singles = [read_matrix(tape, states, [p])[1] for p in probes]
        table = read_matrix(tape, states, probes)
        for i, row in enumerate(table):
            predicted = ''.join(str(int(all(singles[j][h] == '1' for j in letters(i))))
                                for h in range(len(states)))
            assert row == predicted
        selectors = [expand(i, digits) for i, row in enumerate(table) if row.count('1') == 1]
        report['cell'] = measure(states, probes+selectors)
        report['cell']['read'] = table
        stripped = [s ^ states[0] for s in states]
        bare = [read(w) for w in stripped]
        assert not any(map(any, bare))
        report['cell']['without_common'] = read_matrix(tape, stripped, probes)
    elif name == 'cross':
        report['same_partner'] = sum(x == y for x, y in zip(world.sites, world.partners))
        report['partners'] = [world.partners[i] for i in coords]
        report['panels'] = [
            dict(states=s, probes=p, equal=len(set(map(read, s))) == 1) for s, p in panels]
    else:
        assert not panels
        (a, b, z), = joins
        report['splice'] = measure([a, b], [z])
        report['roots_changed'] = [read(w).count(1) for w in roots]
    print(name, len(coords), 'letters,', len(panels), 'maximal programs,',
          len(joins), 'splices', flush=True)
    return report


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    cases = [('cell', 10002), ('join', 30030), ('cross', 10002)]
    records = [extract(folder, name, n) for name, n in cases]
    (folder/'symbols.json').write_text(json.dumps(records, indent=2)+'\n')
