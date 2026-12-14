"""Train the code and the query order on two existing finite problems."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'x/kg'))
import frontier as f


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(name, data):
    path = HERE/(name+'.json')
    raw = json.dumps(data, ensure_ascii=False, separators=(',',':'), sort_keys=True)+'\n'
    if '--write' in sys.argv:
        path.write_text(raw)
    elif raw != path.read_text():
        raise ValueError('evidence changed: '+name)


plan = read(HERE/'plan.json')


def dataset(name):
    if name.startswith('M64'):
        src = ROOT/'x/kg/fibers'/(name+'.json')
        data = read(src)
        n = len(data['reads'])
        # Independent of the historical hitting-set implementation.
        def succeeds(mask):
            seen = {}
            for key, target, row in data['rows']:
                obs = tuple(row[i] for i in f.indices(mask))
                if seen.setdefault(obs,target) != target:
                    return False
            return True
    elif name == 'M65-minimum':
        src = ROOT/'experiments/M65/minimum.json'
        data = read(src)
        n = 10
        def succeeds(mask):
            win = any(a & mask == a for a in data['positive'])
            loss = any(b & mask == mask for b in data['negative'])
            if win == loss:
                raise ValueError('incomplete moment certificates')
            return win
    else:
        raise ValueError(name)
    order = f.Order.grid([['subset',list(range(1 << n))]])
    left, right = plan['split'][name[:3]]
    assert left | right == (1 << n)-1
    values = [int(succeeds(i)) for i, in order.points]
    # A and B can have shared columns. The joint experiment reads their union.
    raw = [f'{values[i & left]}{values[i & right]}{values[i]}' for i, in order.points]
    return order, raw, [int(s == '001') for s in raw], digest(src)


def evaluate(example, code):
    order, raw, bits, sha = example
    field = [code[s] for s in raw]
    assert [a%2 for a in field] == bits
    border = order.border(field, 2)
    scores = {}
    for policy in plan['policies']:
        observer = f.Memory(order)
        assert observer.solve(field.__getitem__,policy) == field
        assert set(border) <= {i for i,v in observer.trace}
        tape = ''.join(observer.tape)
        assert f.decode(order,tape,policy) == field
        scores[policy] = [len(observer.trace),len(tape)]
    return dict(sha256=sha, n=len(field), mandatory=len(border), counts={s:raw.count(s) for s in sorted(set(raw))},
                probes_bits=scores)


def train():
    examples = {name:dataset(name) for name in plan['train']}
    code = f.alphabet([e[:3] for e in examples.values()])
    result = {k:evaluate(ex,code) for k,ex in examples.items()}
    totals = {p:sum(Fraction(r['probes_bits'][p][0],r['n']) for r in result.values())
              for p in plan['policies']}
    choice = min(totals, key=totals.get)
    return dict(train=result, code=code, policy=choice, scores={p:str(v) for p,v in totals.items()},
                plan=digest(HERE/'plan.json'))


if __name__ == '__main__':
    learned = train()
    record('model',learned)
    print(learned)
