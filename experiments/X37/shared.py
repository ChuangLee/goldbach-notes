"""Use M39's match and repair on the same observations as the first run."""
from replace import build,apply,emit,exchange,primes,process,read,specs,summary
import numpy as np


def cases():
    for row in read('private')['records']:
        if row['certificate']['status']=='private-cut':
            yield row['spec']
    g=read('shared-plan')['fresh']
    d=next(specs())['d']
    for x in g['offsets']:
        for w in g['worlds']:
            for arm in g['arms']:
                yield dict(n=2**g['base']+x,q=g['q'],k=g['k'],d=d,arm=arm,world=w)


def select(cells,summary,arr):
    return exchange.solve(cells,{'method':'words'})


def observe(spec,edits,d):
    n=spec['n']
    q=spec['q']
    data,_,arr=build(spec)
    y,h,_=arr
    changed,_=apply(data,arr,edits)
    flags,_=primes(n,spec['k'])
    z=flags[np.maximum(1,n-y-d)]
    def counts(b):
        return np.bincount(y[z&b]%q,minlength=q)
    before=counts(h)
    after=counts(changed)
    return [[i,int(a),int(b)] for i,(a,b) in enumerate(zip(before,after)) if a!=b]


def run():
    recs=[]
    for i,spec in enumerate(cases()):
        _,out=process(spec,select)
        recs.append(out)
        c=out['certificate']
        if i<3 or c.get('after')!=len(out['summary']['visible']):
            print(i,spec['n'],spec['arm'],spec['world'],{k:v for k,v in c.items() if k not in ['edits','pins']},flush=True)
    p=read('shared-plan')['probe']
    old,= [r for r in recs if r['spec']['n']==p['n'] and r['spec']['arm']==p['arm']]
    see=observe(old['spec'],old['certificate']['edits'],p['d'])
    extended=dict(old['spec'],d=sorted(old['spec']['d']+[p['d']]))
    _,rebuilt=process(extended,select)
    _,totals=process(dict(extended,arm='total'),select)
    print('extra',see,rebuilt['certificate'].get('after'),flush=True)
    agg=summary(recs)
    for k,v in agg.items():
        print(k,dict(v))
    emit('shared',dict(stats=agg,records=recs,extra=see,rebuilt=rebuilt,totals=totals))


if __name__=='__main__':
    run()
