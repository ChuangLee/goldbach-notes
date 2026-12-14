"""Compare fresh codes on the same addresses. The adaptive rule is scored separately."""
from scan import HERE,vm,panels,numbers,json,sha256,PLAN,code,price
from freeze import BOUNDS,prog
import layers
import sectors
import numpy as np


def fixed():
    raw = (HERE/'frozen.json').read_bytes()
    if sha256(raw).hexdigest()!='babc75faf798ea4f148b0fe8e229b23f2ecf635679ff840d3f8b11909115e87b':
        raise ValueError('wrong frozen mask')
    result = json.loads(raw)
    lo,hi,step = result['test']
    ns = range(lo,hi+1,step)
    assert result['bounds']==BOUNDS and min(ns)>numbers('transfer')[-1]
    return ns,result['mask']


def all_addresses():
    ns = numbers('primary')
    source = panels.Source(ns[-1])
    data = []
    for n in ns:
        old = [['panel',n],['key',1],['split',211,211],['control','real'],
               ['forget'],['filter',8],['couple'],['price']]
        new = code(n,3,8,'real')
        a,b = [vm.execute(p,panels=source) for p in (old,new)]
        assert a['input']==b['input'] and a['eligible']==b['eligible']==1
        assert sum(map(sum,a['example']['problem']['m']))==sum(map(sum,b['proofs'][0][1]['m']))
        assert vm.execute(old,panels=source,specialize=False)['value']==a['value']
        data.append([n,a['value'],b['value'],a['value']-b['value']])
    return dict(each=data,totals=list(map(sum,zip(*(r[1:] for r in data)))),
                wins=sum(r[-1]>=0 for r in data),strict=sum(r[-1]>0 for r in data))


def physical(t,mask):
    # Re-encode actual positions, bypassing the compiler and its margin summaries.
    on = np.asarray([int(v) for v in mask])[t.key//4]
    key = np.where(on==1,t.key%4,2)
    view = panels.Marked(1,key,t.left,t.right,t.x)
    return view.reports()[0][1]


def evaluate(source,n,world,mask):
    t = sectors.flags(source.rows(n),BOUNDS,world)
    reports = t.reports()
    assert not t.right[t.key%2==1].any()
    u = []
    for i in range(len(BOUNDS)):
        free = t.key==4*i
        u.append(int(t.left[free].sum()+t.right[free].sum()-free.sum()))
    cases = {}
    for kind,policy in [('all','1111'),('train',mask),('adaptive','auto')]:
        r = vm.execute(prog(n,world,policy),panels=source)
        assert r['reports']==vm.digest(reports) and r['deficits']==u
        assert r['merged']==physical(t,r['mask'])
        check = layers.solve(r['merged'])['verified']
        assert check['value']==r['value']
        cases[kind] = r['value']
    assert cases['adaptive']==sum(max(0,z) for z in u)
    assert min(z for k,p in reports for z in (p['row']+p['col']))>=0
    if world=='avoid':
        assert int((t.left*t.right).sum())==cases['adaptive']
    return dict(n=n,mask=r['mask'],deficits=u,pairs=int((t.left*t.right).sum()),
                minimum=min(min(map(min,p['m'])) for i,p in reports),**cases)


def run():
    ns,mask = fixed()
    source = panels.Source(ns[-1])
    worlds = ['real','right','avoid']
    data = {w:[] for w in worlds}
    for n in ns:
        for w in worlds:
            data[w].append(evaluate(source,n,w,mask))
        assert data['real'][-1]['deficits']==data['avoid'][-1]['deficits']
    def summary(rows):
        return dict(totals={k:sum(r[k] for r in rows) for k in ['pairs','all','train','adaptive']},
                    exact=sum(r['train']==r['adaptive'] for r in rows),
                    mixed=sum(min(r['deficits'])<0<max(r['deficits']) for r in rows),
                    minimum=min(r['minimum'] for r in rows),
                    masks={v:sum(r['mask']==v for r in rows) for v in sorted({r['mask'] for r in rows})})
    return dict(same=all_addresses(),mask=mask,summary={w:summary(rows) for w,rows in data.items()},data=data)


if __name__=='__main__':
    print(vm.encode(run()))
