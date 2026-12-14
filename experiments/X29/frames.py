"""Freeze costs, not prose. Fit only on weight-audit, then score two unseen tasks."""
from contextlib import closing
from itertools import permutations
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import atlas
import pulse
import memory
import measure

TRAIN = ('weight-audit',)
TEST = ('boundary-trade','mark-words')
LIMITS = (2560,3072,3584,4096,4608)


def capture():
    costs = {}
    specs = []
    with closing(atlas.connect()) as db:
        active = dict(measure.active(db))
        for task in TRAIN+TEST:
            for role in ['lead',*pulse.ROLES]:
                h,order,keys = pulse.layout(db,task,role)
                reads = [k for k in keys if k in active]
                for k in reads:
                    measure.check(active[k])
                assert reads
                s = memory.request(h,order,keys,reads)
                for k in dict.fromkeys(order+sum(s['groups'].values(),[])):
                    if k not in costs:
                        costs[k] = memory.cost(k,pulse.evidence(db,k))
                specs.append(s)
    return dict(costs=costs,specs=specs)


def evaluate(data,names,policy):
    trace = []
    costs = data['costs']
    for s in data['specs']:
        task = s['header']['focus'].removeprefix('task:')
        if task not in names:
            continue
        g = s['groups']
        required = set(sum((g[k] for k in ('core','move','read','tool')),[]))
        direct = set(g['read'])
        for limit in LIMITS:
            spec = dict(s,header=dict(s['header'],limit=limit))
            h,keys = memory.choose(spec,costs.__getitem__,policy)
            total = memory.size(memory.envelope(h,{}))+sum(costs[k] for k in keys)-bool(keys)
            assert total<=limit
            _,old = memory.choose(spec,costs.__getitem__,'legacy')
            trace.append(dict(task=task,role=h['role'],limit=limit,bytes=total,
                read=len(direct&set(keys)),expected=len(direct),ok=required<=set(keys),
                partial=bool(direct&set(keys)) and not direct<=set(keys),
                complete=direct<=set(keys),anchors=len(required&set(keys)),
                role_keys=len(set(g['role'])&set(keys)),lost=len(set(old)-set(keys))))
    return trace


def score(trace):
    default = [x for x in trace if x['limit']==4096]
    def count(rows,k):
        return sum(x[k] for x in rows)
    return (count(default,'ok'),count(default,'role_keys'),count(trace,'ok'),
            count(trace,'complete'),count(trace,'anchors'),count(trace,'role_keys'),-count(trace,'lost'))


def summary(rows):
    out = {}
    for n in LIMITS:
        r = [x for x in rows if x['limit']==n]
        out[str(n)] = dict(frames=len(r),max_bytes=max(x['bytes'] for x in r),
                           **{k:sum(x[k] for x in r) for k in
                              ['ok','complete','partial','read','expected','role_keys','lost']})
    return out


def fit(data):
    trials = [(score(evaluate(data,TRAIN,p)),p) for p in permutations(('read','move','tool','role'))]
    best = max(trials,key=lambda x:x[0])[1]
    return dict(policy=best,trials=trials)


def report(data):
    selected = fit(data)
    for label,group in [('train',TRAIN),('test',TEST)]:
        selected[label] = {name:summary(evaluate(data,group,pol))
                           for name,pol in [('legacy','legacy'),('first','first'),('chosen',selected['policy'])]}
    return selected


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--capture',action='store_true')
    p.add_argument('--live',action='store_true')
    a = p.parse_args()
    data = capture() if a.capture or a.live else pulse.load(HERE/'costs.json')
    print(pulse.encode(data if a.capture else report(data)))
