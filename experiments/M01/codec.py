"""Learn a shared transition program and replay a field from one reference."""
from collections import Counter
from hashlib import sha256
from itertools import product
import json


def encode(obj):
    return json.dumps(obj, separators=(',', ':'), sort_keys=True).encode()


def project(record):
    # Forget the numerator of each pivot; preserve endpoint multiplicities.
    bars = Counter((d, end or 0) for a, d, end in record['bars'])
    return dict(q=record['q'], generated=record['generated'], rank=record['rank'],
                jumps=sorted([int(n), k] for n, k in record['jumps'].items()),
                bars=sorted([d, t, k] for (d, t), k in bars.items()))


def mask(base, q, program):
    # [gate, period scale, residue, change in jump, change in open count]
    switch, scale, residue, _, _ = program
    jumps = dict(base['jumps'])
    return [n for n in range(3, base['height']+1)
            if (not switch or n in jumps) and n % (q*scale) == residue]


def decode(base, q, program):
    if base['q'] == q:
        return {k: v for k, v in base.items() if k != 'height'}
    _, _, _, dj, db = program
    events = mask(base, q, program)
    jumps = Counter(dict(base['jumps']))
    bars = Counter({(d, t): k for d, t, k in base['bars']})
    for n in events:
        jumps[n] += dj
        bars[n, 0] += db
    return dict(q=q, generated=base['generated'], rank=base['rank'] + dj*len(events),
                jumps=sorted([n, k] for n, k in jumps.items() if k),
                bars=sorted([d, t, k] for (d, t), k in bars.items() if k))


def learn(base, projections, limit):
    # Use an independent, smaller run for calibration.
    def rows(p):
        jumps = dict(p['jumps'])
        holes = {d: k for d, t, k in p['bars'] if not t}
        return [(jumps.get(d, 0), holes.get(d, 0)) for d in range(3, limit+1)]

    before = rows(base)
    training = [(p['q'], rows(p)) for p in projections]

    def loss(program):
        gate, scale, r, dj, db = program
        errors = 0
        for q, after in training:
            for n, ((u, v), target) in enumerate(zip(before, after), 3):
                on = (not gate or u > 0) and n % (q*scale) == r
                errors += (u + dj*on, v + db*on) != target
        return errors

    programs = product((0, 1), range(1, 9), range(8), (-1, 0, 1), (-1, 0, 1))
    return min((loss(p), list(p)) for p in programs)


def compress(raw, spec, calibration):
    projections = {r['q']: project(r) for r in raw['records']}
    base = dict(projections[spec['reference']], height=raw['height'])
    small = {r['q']: project(r) for r in calibration['records']}
    training = [small[q] for q in spec['fit_fields']]
    errors, program = learn(small[spec['reference']], training, spec['fit_height'])
    failed = []
    for q, target in projections.items():
        if decode(base, q, program) != target:
            failed.append(q)
    info = {k: raw[k] for k in ('cuts', 'rule', 'instances', 'nonzero')}
    info.update(fit_errors=errors, failed=failed,
                digest=sha256(encode(list(projections.values()))).hexdigest())
    payload = dict(base=base, program=program, fields=list(projections))
    print('projection bytes', len(encode(list(projections.values()))),
          'encoded bytes', len(encode(payload)), 'program', program, 'mismatches', failed)
    return dict(info=info, **payload)


def verify(bundle):
    records = [decode(bundle['base'], q, bundle['program']) for q in bundle['fields']]
    if sha256(encode(records)).hexdigest() != bundle['info']['digest']:
        raise ValueError('reconstruction mismatch')
    return records
