"""Frozen address family. Read margins first, reveal the withheld targets afterwards."""
import hashlib
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import adjacent
import ladder
import procedure as vm

PLAN=HERE/'plan.json'
assert hashlib.sha256(PLAN.read_bytes()).hexdigest()=='1700e7c552f7172d4ece86aa42d824fa1fb6fb10781d1ee9e9876fda70d5f7cf'
spec=json.loads(PLAN.read_text())


def code(n,d,period,world,fee=True):
    steps=[['panel',n],['ladder',d,spec['threshold'],period,spec['capacity_floor']],
           ['relabel',world],['seal']]
    return steps+([['chord']] if fee else [['shed'],['filter',8],['couple'],['price']])


def actual(table):
    return int((table.left*table.right).sum())


def rectangle(x):
    return max(sum(max(0,-sum(v for i,v in enumerate(col) if s>>i&1)) for col in zip(*x))
               for s in range(1<<len(x)))


def evaluate(source,n,d,period,world,save):
    receipt=vm.execute(code(n,d,period,world),panels=source)
    p,proof,f=receipt['report'],receipt['certificate'],receipt['chord']
    price=ladder.verify(p,proof)
    blind=ladder.solve(ladder.plain(ladder.forget(p)))
    assert price>=blind['value'] and receipt['raw_floor']>=spec['capacity_floor']
    # From here on we may inspect D and pair labels. Neither was given to the optimizer.
    a=adjacent.build(source.rows(n),d,spec['threshold'],period,spec['capacity_floor']).rotate(world)
    assert a.report()==p
    x=a.truth()
    lo,hi=f['interval']
    t=x[-1][0]
    assert lo<=t<=hi and [t+x[i+1][i] for i in range(d-1)]==f['K']
    baseline=max(0,int((a.left[~a.right_closed]+a.right[~a.right_closed]).sum())
                 -int((~a.right_closed).sum()))
    live=~a.left_closed&~a.right_closed
    coarse=max(0,int((a.left[live]+a.right[live]).sum())-int(live.sum()))
    direct=sum(max(0,-v) for row in x for v in row)
    assert price<=direct<=actual(a)
    assert baseline<=coarse
    q=receipt['binary']
    rect=rectangle(x)
    assert q<=min(price,rect)
    loss=direct-price
    # Conditional law, tested only on its stated domain.
    good=max(f['K'])<=lo and t<=0
    if good:
        assert price==-(sum(f['K']))+(d-2)*lo
        assert loss==(d-2)*(t-lo)
        assert coarse==direct
    if period==0:
        assert x==f['ends'][0]==f['ends'][1]
        assert direct==price
    if save:
        examples=[]
        for name,z in zip(('low','high','optimum'),f['ends']+[proof['residual']]):
            alt=a.lift(z)
            forced=sum(max(0,-v) for row in z for v in row)
            assert actual(alt)==forced
            examples.append(dict(name=name,residual=z,pairs=forced))
        example=dict(receipt=receipt,actual=x,assignments=examples,blind=blind)
    else:
        example=None
    summary=dict(n=n,d=d,period=period,world=world,
                 sealed=receipt['sealed'],raw_floor=receipt['raw_floor'],
                 active_floor=receipt['active_floor'],separate=min(p['row']+p['col'])>=0,
                 pp=actual(a),coarse=coarse,direct=direct,
                 single=max(0,-min(map(min,x))),rectangle=rect,binary=q,
                 masked=price,ordinary=blind['value'],levels=len(proof['levels']),
                 left=lo,right=hi,link=t,missing=t-lo,domain=good,loss=loss)
    return summary,example


def block(source,d,period,ns):
    rows=[]
    for n in ns:
        triple=[]
        for world in spec['controls']:
            s,_=evaluate(source,n,d,period,world,False)
            triple.append(s)
        real,rotated,avoid=triple
        assert real['sealed']==avoid['sealed']
        assert real['pp']>=avoid['pp']==real['direct'] and real['masked']==avoid['masked']
        rows.extend(triple)
    return rows


def summarize(rows):
    return dict(sums=len(rows),separate=sum(r['separate'] for r in rows),
                raw_min=min(r['raw_floor'] for r in rows),
                active_min=min(r['active_floor'] for r in rows),
                movable=sum(r['left']<r['right'] for r in rows),
                strict_binary=sum(r['masked']>r['binary'] for r in rows),
                strict_rectangle=sum(r['masked']>r['rectangle'] for r in rows),
                strict_single=sum(r['masked']>r['single'] for r in rows),
                strict_coarse=sum(r['masked']>r['coarse'] for r in rows),
                formula_domain=sum(r['domain'] for r in rows),
                positive_multiple=sum(r['loss']>0 and r['loss']%(r['d']-2)==0 for r in rows),
                **{k:sum(r[k] for r in rows) for k in
                   ('pp','coarse','direct','single','rectangle','binary','masked','ordinary','loss','missing')})


def numbers(name):
    x,y,step=spec[name]
    return [spec['base']+i for i in range(x,y+1,step)]


def run():
    import panels
    ns=numbers('offsets')
    hold=numbers('transfer_offsets')
    source=panels.Source(max(ns+hold))
    rows=[]
    stats={}
    for d,periods,sums in [(spec['groups'],spec['periods'],ns)]+[
            (d,[spec['primary_period']],hold) for d in spec['transfer_groups']]:
        for period in periods:
            group=block(source,d,period,sums)
            rows.extend(group)
            stats[f'{d}/{period}']={w:summarize([s for s in group if s['world']==w])
                                    for w in spec['controls']}
    examples={}
    for period in spec['periods']:
        _,example=evaluate(source,ns[0],spec['groups'],period,'real',True)
        examples[str(period)]=example
    return {'stats':stats,'rows':rows,'examples':examples}


if __name__=='__main__':
    for name,payload in run().items():
        out=HERE/(name+'.json')
        raw=(vm.encode(payload)+'\n').encode()
        if '--write' in sys.argv:
            out.write_bytes(raw)
        if out.read_bytes()!=raw:
            raise ValueError('changed record '+name)
        print(name,len(raw),hashlib.sha256(raw).hexdigest())
