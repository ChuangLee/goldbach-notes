"""Keep coincidences of births only. Neither axis of the incidence matrix is named."""
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
from random import Random

ROOT = Path(__file__).resolve().parent


def extract(run):
    # A pivot born at d and consumed at t is open exactly when d <= h < t.
    diagrams = [Counter((d, t or 0) for _, d, t in r['bars']) for r in run['records']]
    common = diagrams[0].copy()
    for diagram in diagrams[1:]:
        common &= diagram
    diff = [diagram-common for diagram in diagrams]
    if any(t or k != 1 for diagram in diff for (d, t), k in diagram.items()):
        raise ValueError('non-binary incidence or unequal closed intervals')
    return [[d, [i for i, v in enumerate(diff) if (d, 0) in v]]
            for d in sorted({d for v in diff for d, _ in v})]


def erase(events, count, seed, fraction=None):
    rng = Random(seed)
    permutation = list(range(count))
    rng.shuffle(permutation)
    nodes = []
    for i, (_, incident) in enumerate(events):
        tag = int(bool(fraction) and (i+1)*fraction[1] <= len(events)*fraction[0])
        nodes.append((tag, tuple(sorted(permutation[j] for j in incident))))
    rng.shuffle(nodes)
    return permutation, nodes


def refine(count, nodes):
    """Equal symbols survive until a neighborhood distinguishes them."""
    symbols = [0]*count
    trace = [1]
    while True:
        ports = [[] for _ in symbols]
        for tag, edge in nodes:
            key = (tag, tuple(sorted(symbols[j] for j in edge)))
            for j in edge:
                ports[j].append(key)
        words = [(s, tuple(sorted(row))) for s, row in zip(symbols, ports)]
        lookup = {word: i for i, word in enumerate(sorted(set(words)))}
        new = [lookup[w] for w in words]
        if new == symbols:
            break
        symbols = new
        trace.append(len(lookup))
    # A constructive witness that no invariant of this input separates a tie.
    for a in range(count):
        for b in range(a):
            if symbols[a] != symbols[b]:
                continue
            swap = {a: b, b: a}
            image = Counter((tag, tuple(sorted(swap.get(v, v) for v in edge))) for tag, edge in nodes)
            if image != Counter(nodes):
                raise ValueError('unresolved color class, no simple swap witness')
    return symbols, trace


def replay(events, fields, cap, seed, fraction=None):
    # Only the anonymous graph enters the operation.
    prefix = [row for row in events if row[0] <= cap]
    perm, nodes = erase(prefix, len(fields), seed, fraction)
    symbols, trace = refine(len(fields), nodes)
    ties = [[fields[a], fields[b]] for a in range(len(fields)) for b in range(a+1, len(fields))
            if symbols[perm[a]] == symbols[perm[b]]]
    return len(set(symbols)), ties, trace


def learn(events, fields):
    # Shortest denominator, then smallest numerator. Freeze at the M01 cap.
    for den in range(2, 33):
        for num in range(1, den):
            if all(replay(events, fields, n, n, (num, den))[0] == len(fields)
                   for n in range(311, 385)):
                return [num, den]
    raise ValueError('no one-bit cut found')


def evaluate(events, spec):
    fields = spec['fields']
    cut = learn(events, fields)
    ranges, failed = [], []
    for h in range(300, spec['cap']+1):
        k, ties, trace = replay(events, fields, h, h)
        if any(replay(events, fields, h, seed) != (k, ties, trace) for seed in (10, 23, 108)):
            raise ValueError('sensitive to names or order')
        key = [k, ties[0] if len(ties) == 1 else ties]
        if not ranges or ranges[-1][2:] != key:
            ranges.append([h, h, *key])
        else:
            ranges[-1][1] = h
        if h >= 311 and replay(events, fields, h, h, cut)[0] < len(fields):
            failed.append(h)
    result = dict(ranges=ranges, fraction=cut, failed=failed, tape=events,
                  trace384=replay(events, fields, 384, 0)[2])
    print('ranges', ranges, 'tag', cut, 'failures', failed, 'trace', result['trace384'])
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--raw', type=Path)
    args = parser.parse_args()
    spec = json.loads((ROOT/'prediction.json').read_text())
    dest = ROOT/'tape.json'
    if args.raw:
        raw = json.loads(args.raw.read_text())
        if raw['height'] != spec['cap'] or [r['q'] for r in raw['records']] != spec['fields']:
            raise ValueError('measurement schema mismatch')
        result = evaluate(extract(raw), spec)
        result['run'] = {k: raw[k] for k in ('height', 'cuts', 'instances', 'nonzero')}
        result['sha256'] = sha256(args.raw.read_bytes()).hexdigest()
        dest.write_text(json.dumps(result, separators=(',', ':'))+'\n')
    else:
        archive = json.loads(dest.read_text())
        result = evaluate(archive['tape'], spec)
        if any(result[k] != archive[k] for k in result):
            raise ValueError('replay mismatch')
    if result['ranges'] != [[a, b, k, sorted(pair, key=spec['fields'].index)]
                            for a, b, k, pair in spec['prediction']]:
        raise SystemExit('prediction mismatch')
