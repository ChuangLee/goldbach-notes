"""Roll two controls on discovery. Lock the programs before test evaluation."""
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import panels
import procedure as vm

RAW = (HERE/'plan.json').read_bytes()
if sha256(RAW).hexdigest()!='19d4c7e3ac4020bde6571ee5d5fc6bcaac170a65bef273d4801423eb2b0ef401':
    raise ValueError('plan changed')
PLAN = json.loads(RAW)


def numbers(phase):
    lo,hi = PLAN[phase]
    return range(PLAN['base']+lo,PLAN['base']+hi+1,PLAN['step'])


def program(n,choice,world):
    k,a,b = choice
    return [['panel',n],['key',k],['split',a,b],['control',world],
            ['forget'],['filter',PLAN['minimum']],['couple'],['price']]


def observe(choices,phase):
    ns = numbers(phase)
    source = panels.Source(ns[-1])
    results = {k:{w:[] for w in PLAN['controls']} for k in choices}
    for n in ns:
        for choice,row in results.items():
            for world in row:
                r = vm.execute(program(n,choice,world),panels=source,trace=False)
                row[world].append(r['value'])
            if row['real'][-1]!=row['avoid'][-1]:
                raise ValueError('a within-cell permutation changed the reports')
    def aggregate(row):
        return {w:[sum(v>0 for v in vs),sum(vs)] for w,vs in row.items()}
    return [dict(choice=k,world=aggregate(row),**(dict(each=row) if phase=='test' else {}))
            for k,row in results.items()]


def best(data,control):
    def score(item):
        k,a,b = item['choice']
        h,t = item['world']['real']
        u,v = item['world'][control]
        return h-u,t-v,t,-a-b,-k,-a,-b
    return max(data,key=score)['choice']


def train():
    bounds = PLAN['bounds']
    data = observe(product(PLAN['keys'],bounds,bounds),'discovery')
    winners = [best(data,w) for w in ('global','right')]
    valid = observe(winners,'validation')
    chosen = best(valid,'right')
    return dict(discovery=data,validation=valid,winners=winners,chosen=chosen,
                plan=sha256(RAW).hexdigest())


def test(locked):
    if sha256((vm.encode(locked)+'\n').encode()).hexdigest()!='09d7c27f5585a32c64d7ecab878414054d988f00c44b80655a2198a31eaefa4f':
        raise ValueError('changed training artifact')
    winners = [tuple(k) for k in locked['winners']]
    if locked['plan']!=sha256(RAW).hexdigest() or list(best(locked['validation'],'right'))!=locked['chosen']:
        raise ValueError('bad selection')
    return dict(training=vm.digest(locked),selected=locked['chosen'],rows=observe(winners,'test'))


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('phase',choices=['train','test'])
    args = p.parse_args()
    result = train() if args.phase=='train' else test(json.loads((HERE/'train.json').read_text()))
    print(vm.encode(result))
