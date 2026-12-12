"""Grow anonymous ternary programs. Run this file directly to build pool.jsonl and model.json."""
import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import product
from multiprocessing import Pool
from pathlib import Path

from f3 import ZERO, dot, kernel, sparse
from machine import DIFF, batch, evaluate, gates, grammar, inputs, relearn, table

HERE = Path(__file__).resolve().parent
PORTS = list(grammar(3, 2))


def norm(t):
    return t if next((v for v in t if v), 0) != 2 else bytes(-v % 3 for v in t)


def descendants(basis):
    for s in product(range(3), repeat=len(basis)):
        if next((v for v in s if v), 0) == 1:
            yield norm(bytes(sum(x*y for x, y in zip(s, col)) % 3 for col in zip(*basis)))


def blind(t):
    # Can we change the token of a+b arbitrarily without changing the result?
    return all(t[9*x+y] == t[9*row[x]+row[y]]
               for x in range(9) for y in range(9) for row in DIFF)


def fit(t, data):
    return [list(sparse(v)) for v in kernel(evaluate(data, t))]


def init(data):
    global training
    training = data


def score(t):
    return sum(1 for _ in kernel(evaluate(training, t)))


def check(model, data):
    cols = evaluate(data, model['lut'])
    errors = [dot(rule, cols) for rule in model['rules']]
    return sum((a | b).bit_count() for a, b in errors)


def train(jobs, seed_only=None):
    data = batch(PORTS, inputs(3, 640, 1, 14, 123), 234)
    seeds, children = [], {}
    for i, m in enumerate(gates()):
        if seed_only is not None and i != seed_only:
            continue
        lut = table(m)
        rules = fit(lut, data)
        parent = dict(m=m, k=len(rules), blind=blind(lut))
        if seed_only is not None:
            parent.update(id=i, rules=rules)
        if rules:
            basis = list(relearn(data, rules))
            parent['dim'] = len(basis)
            for t in descendants(basis):
                children.setdefault(t, []).append(i)
        seeds.append(parent)

    active = sorted(t for t in children if not blind(t))
    if not active:
        raise ValueError('no active descendants')
    with Pool(jobs, initializer=init, initargs=(data,)) as pool:
        scores = pool.map(score, active)
    best = max(scores)
    lut = active[scores.index(best)]
    rules = fit(lut, data)
    refit = list(relearn(data, rules))
    model = dict(lut=list(lut), rules=rules, parents=children[lut],
                 dim=len(refit), recovered=len(refit) == 1 and norm(refit[0]) == lut)
    meta = dict(version=1, field=3, samples=640, ports=PORTS, seeds=seeds, count=len(children),
                active=len(active), histogram=dict(sorted(Counter(scores).items())),
                winners=scores.count(best), model=model)
    # Keep the full population and the indices of each ancestor for future mutation.
    ranks = dict(zip(active, scores))
    population = [[''.join(map(str, t)), ps, ranks.get(t)] for t, ps in sorted(children.items())]
    return meta, population


def verify(meta, count):
    if meta['ports'] != json.loads(json.dumps(PORTS)):
        raise ValueError('port order changed')
    model = meta['model']
    xs = inputs(3, count, 32, 127, 311)
    real = check(model, batch(PORTS, xs, 715))
    noise = check(model, batch(PORTS, xs, 715, scramble=True))
    return dict(trials=count*len(model['rules']), errors=real, scrambled_errors=noise)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--jobs', type=int, default=4)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check', action='store_true')
    mode.add_argument('--single', type=int, choices=range(40), metavar='ID',
                      help='start from just one seed, compare only after selection')
    args = parser.parse_args()
    path = HERE / 'model.json'
    if args.single is not None:
        run, _ = train(args.jobs, args.single)
        # The full population and its winner are invisible to this run.
        target = json.loads(path.read_text())['model']['lut']
        print('ancestor', run['seeds'][0], 'active', run['active'],
              'scores', run['histogram'], 'same table', run['model']['lut'] == target)
        raise SystemExit(0 if run['model']['lut'] == target else 1)
    if args.check:
        meta = json.loads(path.read_text())
        assert sha256((HERE / 'pool.jsonl').read_bytes()).hexdigest() == meta['pool_sha256']
    else:
        meta, pop = train(args.jobs)
        buf = ''.join(json.dumps(row, separators=(',', ':'))+'\n' for row in pop).encode()
        meta['pool_sha256'] = sha256(buf).hexdigest()
        (HERE / 'pool.jsonl').write_bytes(buf)
        meta = json.loads(json.dumps(meta))
        meta['validation'] = verify(meta, 4096)
        path.write_text(json.dumps(meta, separators=(',', ':'))+'\n')
    print({k: v for k, v in meta.items() if k not in ('seeds', 'ports', 'model')})
    print('recovered', meta['model']['recovered'], 'parents', meta['model']['parents'])
    result = verify(meta, 4096) if args.check else meta['validation']
    print(result)
    if result != meta['validation'] or result['errors'] or not result['scrambled_errors']:
        raise SystemExit('transfer test failed')
