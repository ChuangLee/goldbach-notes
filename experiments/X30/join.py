"""Every period of the frozen family is charged on each new N."""
from trial import HERE,vm,hashlib,json,sys
import reflection

raw=(HERE/'join-plan.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='51c68f78330a4eb8e2011a2070aca3cd601135c2910684c4387cf970ba33b1f6'
plan=json.loads(raw)


def inclusive(lo,hi,step):
    return range(lo,hi+1,step)


def run(ns):
    rows=[]
    for n in ns:
        tab=reflection.Cross(reflection.Source(n,plan['k']))
        good=[]
        eligible=0
        for g in inclusive(*plan['g']):
            trial=tab.evaluate(g,False)
            if trial is None:
                continue
            eligible+=1
            assert trial['alone']==[0,0]
            if trial['joint']:
                if not good:
                    check=tab.evaluate(g)
                    assert all(check[k]==v for k,v in trial.items())
                    trial=check
                good.append(trial)
        rows.append(dict(n=n,both_zero=eligible,successes=good))
    return dict(rows=rows,sums=len(ns),trials=len(ns)*len(inclusive(*plan['g'])),
                eligible=sum(d['both_zero'] for d in rows),
                wins=sum(len(d['successes']) for d in rows),
                verified=sum(any('assignment' in z for z in d['successes']) for d in rows),
                separated=sum(bool(d['successes']) for d in rows))


if __name__=='__main__':
    result=dict(pilot=run(plan['pilot']),
                holdout=run([plan['base']+v for v in inclusive(*plan['offsets'])]))
    path=HERE/'join.json'
    raw=vm.encode(result)+'\n'
    if '--write' in sys.argv:
        path.write_text(raw)
    if path.read_text()!=raw:
        raise ValueError('changed two-period test')
    for name,r in result.items():
        assert r['verified']==r['separated']
        print(name,{k:v for k,v in r.items() if k!='rows'})
        print(next((d for d in r['rows'] if d['successes']),None))
