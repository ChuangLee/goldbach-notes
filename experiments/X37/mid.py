"""Compare the original and corrected objective on rough composite midpoints."""
import numpy as np
import check
from replace import apply,build,digest,emit,exchange,process,read
from shared import select


def compare(spec,words=True):
    n=spec['n']
    data,info,arr=build(spec,legacy_diagonal=True)
    c=select(data,info,arr) if words else exchange.solve(data)
    if c['status']!='attained':
        return c['status']
    y,h,_=arr
    b,_=apply(data,arr,c['edits'])
    P,ok=check.screen(n,spec['k'])
    assert np.array_equal(y,ok.nonzero()[0])
    src=P.copy()
    dst=P.copy()
    src[y],dst[y]=h,b
    row=[n,spec['arm'],spec['world'],[int(v[n//2]) for v in (P,src,dst)],
         c['before'],check.count(src,n),c['after'],check.count(dst,n),digest(b)]
    return row


def run():
    p=read('private')['records']
    s=read('shared')
    before=read('diagonal')
    invalid=[]
    for name,recs in [('private',p),('shared',s['records']+[s['rebuilt'],s['totals']])]:
        for i,r in enumerate(recs):
            result=compare(r['spec'],name=='shared')
            if isinstance(result,list) and (result[4]!=result[5] or result[6]!=result[7]):
                invalid.append([name,i]+result)
    assert invalid==before['invalid']
    plan=read('mid-plan')
    rows=[]
    for y in plan['midpoints']:
        n=2*y
        P,ok=check.screen(n,plan['k'])
        assert ok[y] and not P[y]
        for w in plan['worlds']:
            for arm in plan['arms']:
                spec=dict(n=n,q=plan['q'],k=plan['k'],world=w,arm=arm,d=plan['d'])
                legacy=compare(spec)
                _,out=process(spec,select)
                audit=check.audit(out) if out['certificate']['status']=='attained' else None
                rows.append(dict(legacy=legacy,record=out,audit=audit))
    a=[r['legacy'] for r in rows if isinstance(r['legacy'],list)]
    stats=dict(n=len(rows),old_attained=len(a),old_count_error=sum(x[4]!=x[5] or x[6]!=x[7] for x in a),
               old_wrong_after=sum(x[6]!=x[7] for x in a),corrected=sum(r['audit'] is not None for r in rows))
    print(stats)
    emit('mid',dict(stats=stats,records=rows))


if __name__=='__main__':
    run()
