"""Replay M06, export the machines, perturb them, and read the 3+11 lanes."""
from hashlib import sha256
from math import isqrt
import json

import codec
from search import HERE, TRAIN, VM, TABLES, apply, compile_model, events, generate, library, raw_tape

LIMIT, PAIR_LIMIT = 2**23 - 1, 2**18
SHIFT_LIMIT = 2**21 - 1


def mark(n, rule, cap=None):
    exp, first, prune = rule
    blocked, writes, bases = bytearray(n+1), 0, []
    for d in range(3, (cap if cap is not None else n)+1, 2):
        unit = d**exp
        if first*unit > n:
            break
        if prune and blocked[unit]:
            continue
        bases.append(d)
        size = (n-first*unit)//(2*unit)+1
        blocked[first*unit::2*unit] = bytes([1])*size
        writes += size
    return blocked, writes, bases


def compile_mask(model):
    e, j, code, genes = model
    assert not any(TABLES[code])
    image = bytearray(TRAIN+1)
    work = 0
    for _, v in events(TRAIN, e, j):
        image[v] = 1
        work += 1
    ranks = []
    for exponent in range(1, 7):
        for first in (1, 3):
            for prune in (0, 1):
                rule = [exponent, first, prune]
                z, writes, _ = mark(TRAIN, rule)
                ranks.append([sum(a != b for a, b in zip(z, image)), writes, rule])
    ranks.sort()
    assert ranks[0][0] == 0
    return dict(genes=genes, rule=ranks[0][-1], graph_writes=work, train=ranks)


def decode(n, machine):
    raw = raw_tape(n, machine['genes'])
    mask, _, _ = mark(n, machine['rule'])
    return bytearray(v & (1-b) for v, b in zip(raw, mask))


def stress(model):
    e, j, _, genes = model
    raw = raw_tape(SHIFT_LIMIT, genes)
    perturbed = raw.copy()
    donors = range(4115, len(raw), 160)
    for q in donors:
        perturbed[q] ^= 1
        perturbed[q-16] ^= 1
    graph = list(events(SHIFT_LIMIT, e, j))
    ref = VM['reference'](SHIFT_LIMIT)
    stats = {}
    for code in [0, 4, None]:
        def update(x):
            return VM['feedback'](x.copy(), e, j) if code is None else apply(x, graph, code)
        clean, noisy = update(raw), update(perturbed)
        stats['M05' if code is None else str(code)] = dict(
            clean_error=sum(x != y for x, y in zip(clean, ref)),
            noisy_error=sum(x != y for x, y in zip(noisy, ref)),
            spread=sum(a != b and x == y for a, b, x, y in zip(clean, noisy, raw, perturbed)))
    return dict(limit=SHIFT_LIMIT, flips=2*len(donors), results=stats)


def splice(machine, n):
    # Directly form the two corrections from rho and geometric occupancy.
    # No P prefix. Only the last scoring step uses a sieve.
    rho, sigma = [0]*(n+1), [0]*(n//2+1)
    for x in range(1, isqrt(n//2)+1, 2):
        u = 2*x*x
        for y in range(1, isqrt(n-u)+1, 2):
            rho[u+y*y] += 1
    for d in range(1, n//2+1, 2):
        for k in range(d, n//2+1, 2*d):
            sigma[k] += d
    a, b = rho[3::16], rho[11::16]
    base = [v//8 for v in sigma[7::8]]
    product = VM['product']
    def read(cap):
        blocked, writes, used = mark(n, machine['rule'], cap)
        c, d = [[v - (v%2)*(1-hit) for v, hit in zip(row, blocked[r::16])]
                for r, row in [(3, a), (11, b)]]
        values = [s-x-y+z for s, x, y, z in zip(base, product(c, b), product(a, d), product(c, d))]
        return [cap, len(used), writes, values]
    caps = [1, 3, 5, 11, 31, 63, 127, 255, isqrt(n)]
    slices = [read(k) for k in caps]
    ref = VM['reference'](n)
    actual = product(ref[3::16], ref[11::16])
    assert len(actual) == len(base) == n//16
    errors = []
    for cap, size, writes, values in slices:
        err = [i for i, v in enumerate(values) if v != actual[i]]
        errors.append([cap, size, writes, len(err), 16*err[0]+14 if err else None])
    return dict(limit=n, rows=len(base), errors=errors, positive=sum(v > 0 for v in actual))


def evaluate(model, machine):
    n = LIMIT
    state = generate(n, model)
    mask = decode(n, machine)
    ref = VM['reference'](n)
    blocked, writes, bases = mark(n, machine['rule'])
    e, j = model[:2]
    image = bytearray(n+1)
    for _, dst in events(n, e, j):
        image[dst] = 1
    return dict(limit=n, held_out=(n-TRAIN)//2, train_errors=sum(
        x != y for x, y in zip(mask[:TRAIN+1], ref[:TRAIN+1])),
        test_errors=sum(x != y for x, y in zip(mask[TRAIN+1:], ref[TRAIN+1:])),
        machine_vs_mask=sum(x != y for x, y in zip(state, mask)),
        image_errors=sum(x != y for x, y in zip(blocked, image)),
        bases=len(bases), writes=writes, sha256_u8=sha256(mask).hexdigest())


def main():
    grouped = library()
    tree, stats = codec.build(grouped)
    stats['single'] = codec.build(grouped, combine=False)[1]
    stats['control'] = codec.controls(grouped)
    fit = compile_model(grouped)
    trace = fit['modes']['adaptive']['queries']
    replies = {(x if m == 'parity' else -x):b for m, x, b, _ in trace}
    stats['parent'], leaf = codec.read(tree, replies.__getitem__)
    assert leaf == fit['winner']
    print('tree', stats, flush=True)
    extension, splits = codec.extend(tree, library(32767), 32767, stats['parent'])
    print('extension', extension, flush=True)
    model = fit['winner']
    machine = compile_mask(model)
    print('fit', fit['words'], model, machine['rule'], flush=True)
    results = dict(codec=stats, extension=extension, held_out=evaluate(model, machine), perturb=stress(model),
                   pair=splice(machine, PAIR_LIMIT))
    print(results['held_out'])
    for name, obj in [('fit', fit), ('machine', machine), ('test', results),
                      ('codec', tree), ('splits', splits)]:
        (HERE/(name+'.json')).write_text(json.dumps(obj, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    main()
