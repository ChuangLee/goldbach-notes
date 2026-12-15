"""Solve the application setter's task without importing the setter's solver.

Only input data and the public task definition are shared. Count pairs by bit
reflection and work on subspaces. A minimum obstruction is a minimum number
of rows whose failures cover all affordable actions.
"""
from functools import lru_cache, reduce
from itertools import combinations
from operator import or_, xor
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def measure(data):
    d = data['d']
    vectors = [int(w, 16) for w in data['vectors_hex']]
    n = max(data['targets'])
    assert max(data['ks']) <= 2 and len(vectors) == d
    tape = {}
    for x in range(1, 1 << d):
        cost = reduce(xor, (vectors[i] for i in bits(x)))
        support = [b for b, w in data['rows'] if (x & w).bit_count() % 2]
        assert len(set(support)) == len(support) and all(0 <= b <= n for b in support)
        tape[x] = cost, sum(1 << i for i in support), sum(1 << (n-i) for i in support)
    for k in range(1, max(data['ks']) + 1):
        for masks in combinations(tape, k):
            # The three nonzero words of a binary plane are a, b, a XOR b.
            if k == 2 and masks[0] ^ masks[1] < masks[1]:
                continue
            raw, a, rev = [reduce(or_, column) for column in zip(*(tape[x] for x in masks))]
            counts = tuple((a & (rev >> (n-N))).bit_count() for N in data['targets'])
            yield raw.bit_count(), masks, counts


def cover(rows, targets, count):
    """Smallest cover of active codes. First discard dominated targets."""
    full = (1 << count) - 1
    if not full:
        return [], 0
    unique = {}
    for n, row in zip(targets, rows):
        if row:
            unique.setdefault(row, n)
    good = []
    for mask in sorted(unique, key=int.bit_count, reverse=True):
        if not any(mask & old == mask for old in good):
            good.append(mask)
    assert reduce(or_, good, 0) == full
    choices = [[] for _ in range(count)]
    for j, mask in enumerate(good):
        for i in bits(mask):
            choices[i].append(j)
    order = sorted(range(count), key=lambda i: len(choices[i]))

    @lru_cache(None)
    def solve(left):
        if not left:
            return ()
        i = next(i for i in order if left & (1 << i))
        branches = sorted(choices[i], key=lambda j: (good[j] & left).bit_count(), reverse=True)
        best = None
        seen = []
        for j in branches:
            rest = left & ~good[j]
            if not rest:
                return (j,)
            if any(old & rest == old for old in seen):
                continue
            seen.append(rest)
            if best:
                width = max((v & rest).bit_count() for v in good)
                if 1 + (rest.bit_count() + width - 1) // width >= len(best):
                    continue
            trial = (j,) + solve(rest)
            if best is None or len(trial) < len(best):
                best = trial
        return best
    answer = solve(full)
    assert reduce(or_, (good[j] for j in answer), 0) == full
    return sorted(unique[good[j]] for j in answer), solve.cache_info().currsize


def solve(data):
    actions = sorted(measure(data))
    answers, proofs = [], []
    for k in data['ks']:
        allowed = [a for a in actions if len(a[1]) <= k]
        minimum = [(min(col), c, ms) for c, ms, col in allowed]
        targets = data['targets']
        for t in data['thresholds']:
            best = [next((c for c, _, v in allowed if v[j] >= t), None)
                    for j in range(len(targets))]
            local = None if None in best else max(best)
            price, masks = next(((c, ms) for m, c, ms in minimum if m >= t), (None, []))
            answers.append(dict(k=k, t=t, local=local, joint=price, masks=list(masks)))
            # Give adverse target sets for the local bill and the last lower bill.
            limits = [("below", price - 1 if price is not None else allowed[-1][0])]
            if local is not None and local != price:
                limits += [('local', local)]
            witness = {}
            for tag, bound in limits:
                pool = [col for c, _, col in allowed if c <= bound]
                rows = [sum(1 << i for i, val in enumerate(row) if val < t)
                        for row in zip(*pool)]
                cert, visited = cover(rows, targets, len(pool))
                witness[tag] = dict(budget=bound, rows=cert, codes=len(pool), subproblems=visited)
            j = best.index(local)
            proofs.append(dict(k=k, t=t, extremal=targets[j], checks=witness))
    return (dict(id=data['id'], answers=answers), dict(id=data['id'], certificates=proofs,
            subspaces=len(actions), count_evaluations=len(actions)*len(data['targets']),
            retained_positions=len(data['rows']), rows=len(data['targets'])))


if __name__ == '__main__':
    result, evidence = solve(json.load(sys.stdin))
    for label, doc in (('proposal', result), ('obstructions', evidence)):
        out = HERE / (label + '-' + doc['id'] + '.json')
        raw = json.dumps(doc, ensure_ascii=False, separators=(',', ':')) + '\n'
        if '--check' in sys.argv:
            assert out.read_text() == raw, label
        else:
            out.write_text(raw)
    for row, proof in zip(result['answers'], evidence['certificates']):
        print(*(row[k] for k in ('k', 't', 'local', 'joint')),
              {k: len(v['rows']) for k, v in proof['checks'].items()})
