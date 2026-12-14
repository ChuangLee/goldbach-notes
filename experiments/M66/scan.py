"""Run the frozen schedule. Only the judge gets cell sums or the two prime bits."""
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import bands
import layers
import panels
import price
import procedure as vm
import weigh
import numpy as np

RAW = (HERE/'plan.json').read_bytes()
SHA = sha256(RAW).hexdigest()
if SHA!='2b783578663b1280f78443ed3d7a1bd21a11c6f7290ed7a1ab99132de1282119':
    raise ValueError('plan changed')
PLAN = json.loads(RAW)
assert PLAN['wheel']==panels.H


def numbers(key):
    a,b,step = PLAN[key]
    return range(PLAN['base']+a,PLAN['base']+b+1,step)


def code(n,d,b,world,lag=0):
    return [['panel',n],['bands',d,b,PLAN['bound'],lag,world],['forget'],['filter',8],['layers']]


def cuts(p):
    # Direct enumeration of all binary prices. Also includes the zero price.
    r,c,m = layers.check_input(p)
    return max(layers.charge(r,c,m,[(i>>u)&1 for u in range(len(r))],
                             [(j>>v)&1 for v in range(len(c))])
               for i in range(1<<len(r)) for j in range(1<<len(c)))


def read(source,n,d,b,world,lag=0,independent=False):
    prog = code(n,d,b,world,lag)
    result = vm.execute(prog,panels=source)
    trial = bands.make(source,source.rows(n),*prog[1][1:])
    reports = trial.reports()
    assert vm.digest(reports)==result['reports']
    p = reports[0][1]
    audit = trial.audit()
    if world!='global':
        assert audit['bad']==0
        for a in [trial.right,trial.original]:
            assert not a[trial.actual].any()
        tags = trial.strata
        assert np.array_equal(bands.counts(tags,trial.right==1,4*d),
                              bands.counts(tags,trial.original==1,4*d))
    assert trial.right.sum()==trial.original.sum()
    if world=='avoid':
        g = 4*trial.cells+trial.strata%4
        size = np.bincount(g)
        l = bands.counts(g,trial.left==1,len(size))
        r = bands.counts(g,trial.right==1,len(size))
        assert audit['truth']==int(np.maximum(0,l+r-size).sum())
        assert np.array_equal(r,bands.counts(g,trial.original==1,len(size)))
    assert audit['minimum']>=b
    collapsed = audit.pop('collapsed')
    flat = weigh.margins(collapsed)
    if not lag and world!='global':
        assert flat['pairs']==max(0,audit['pooled']) and sum(audit['band'])==audit['pooled']
    item = dict(n=n,d=d,b=b,world=world,lag=lag,report=p,eligible=bool(result['eligible']),
                short=flat['pairs'],separate=flat['separate'],**audit)
    assert item['eligible']==(min(p['row']+p['col'])>=0)
    if not item['eligible']:
        return item
    key,problem,cert = result['proofs'][0]
    v = layers.verify(problem,cert)
    assert key==0 and p==problem and result['curves']==[[0,v]]
    assert v['value']<=sum(max(0,z) for row in audit['cell'] for z in row)<=audit['truth']
    if not lag and world!='global':
        lower = audit['pooled']-audit['reserve_loss']
        upper = sum(max(0,z) for z in audit['band'])+audit['reserve_pairs']
        assert lower<=v['value']<=upper
        item['fixed'] = lower
    if independent:
        assert v['binary']==cuts(p)
        x = price.solve(p)
        assert int(price.verify(p,x)['value'])==v['value']
    return dict(item,**v)


def aggregate(data):
    ok = [r for r in data if r['eligible']]
    return dict(n=len(data),eligible=len(ok),minimum=min(r['minimum'] for r in data),
        positive=sum(r['value']>0 for r in ok),beats_both=sum(r['value']>max(r['single'],r['binary']) for r in ok),
        beats_binary=sum(r['extra']>0 for r in ok),all_levels=sum(r['depth']==r['d']-1 for r in ok),
        fixed_exact=sum(r.get('fixed')==r['value'] for r in ok),
        flat_eligible=sum(r['separate'] for r in ok),
        all_deficits=sum(min(r['band'])>=0 for r in ok),
        above_flat=sum(r['value']>r['short'] for r in ok),
        totals={k:sum(r[k] for r in ok) for k in ('single','binary','value','short','truth','bad')},
        depth=[r['depth'] for r in ok])


def primary():
    ns = numbers('primary')
    source = panels.Source(ns[-1])
    d,b = PLAN['primary_d'],PLAN['reserve']
    data = {w:[] for w in [*PLAN['worlds'],'remote']}
    for n in ns:
        for w in data:
            if w=='remote':
                row = read(source,n,d,b,'real',lag=PLAN['shift'])
            else:
                row = read(source,n,d,b,w,independent=w=='real')
            data[w].append(row)
        assert data['real'][-1]['report']==data['avoid'][-1]['report']
        assert data['real'][-1]['truth']>=data['avoid'][-1]['truth']
    return dict(plan=SHA,summary={w:aggregate(a) for w,a in data.items()},data=data)


def transfer():
    ns = numbers('transfer')
    source = panels.Source(ns[-1])
    data = {}
    for n in ns:
        count = len(source.rows(n).x)
        for d in PLAN['transfer_d']:
            for mode,b in [('thin',8),('wide',max(8,count//(32*d*d)))]:
                row = read(source,n,d,b,'real')
                data.setdefault(f'{mode}{d}',[]).append(row)
    keys = ['n','eligible','b','minimum','depth','curve','single','short','truth','fixed','band']
    return dict(plan=SHA,summary={k:aggregate(a) for k,a in data.items()},
                readings={k:[{field:r[field] for field in keys if field in r} for r in a]
                          for k,a in data.items()})


if __name__=='__main__':
    print(vm.encode({'primary':primary,'transfer':transfer}[sys.argv[1]]()))
