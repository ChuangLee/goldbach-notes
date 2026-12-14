"""A new block after the public-screen search. An erased guarantee changes the code path."""
from search import HERE,PLAN,panels,program,vm
import numpy as np
import price

NS = range(PLAN['base']+386,PLAN['base']+449,2)


def code(n,d,w):
    body = program(n,(1,211,211),w)
    return body[:3]+[['flip',d]]+body[3:]


def evaluate(source,n,d,w):
    tape = code(n,d,w)
    result = vm.execute(tape,panels=source)
    assert result['reduction']=='general'
    original = source.rows(n).group(1).mark(211,211).flip(d)
    row = original.rotate(w)
    assert not row.right[row.hidden==1].any()
    if w=='right':
        for j in (0,1):
            for b in (0,1):
                mask = (row.key%2==j)&(row.hidden==b)
                assert np.array_equal(row.right[mask],np.roll(original.right[mask],1))
    m = np.bincount(row.key,minlength=4)
    def sums(x):
        return np.bincount(row.key[x==1],minlength=4)
    l,r,pp = map(sums,(row.left,row.right,row.left*row.right))
    u = l+r-m
    net = u-(l+r)[::-1]
    report = dict(mode='margins',m=m.reshape(2,2).tolist(),row=(-u.reshape(2,2).sum(axis=1)).tolist(),
                  col=(-u.reshape(2,2).sum(axis=0)).tolist())
    assert result['reports']==vm.digest([(0,report)])
    eligible = min(m)>=8 and min(report['row']+report['col'])>=0
    assert int(eligible)==result['eligible']
    basic = max(0,int(u.max()))
    both = int((pp>0).sum())
    out = dict(eligible=bool(eligible),cells=both,minimum=int(m.min()),single=basic,
               cost=result['value'],pp=int(pp.sum()))
    if eligible:
        q = max(0,int(net.max()))
        assert result['value']==q<=basic
        old = max(0,report['row'][1]-report['col'][0]-report['m'][1][1])
        out.update(shortcut=old,lost=basic-q)
        if q!=old or (n==NS[0] and d==1):
            out['witness'] = dict(N=n,d=d,world=w,report=report,net=net.tolist(),
                                  left=l.tolist(),right=r.tolist(),pairs=pp.tolist())
    return out


def run():
    source = panels.Source(NS[-1])
    summary = []
    failures = []
    for w in ('real','right'):
        for d in range(1,8):
            data = [evaluate(source,n,d,w) for n in NS]
            kept = [v for v in data if v['eligible']]
            wrong = [v for v in kept if v['shortcut']!=v['cost']]
            if wrong:
                ex = wrong[0]['witness']
                assert int(price.verify(ex['report'],price.solve(ex['report']))['value'])==wrong[0]['cost']
                failures.append(wrong[0])
            summary.append(dict(world=w,d=d,eligible=len(kept),wrong=len(wrong),
                                minimum=min(v['minimum'] for v in data),
                                two=sum(v['cells']==2 for v in data),
                                hits=sum(v['cost']>0 for v in kept),
                                cost=sum(v['cost'] for v in kept),
                                single=sum(v['single'] for v in kept)))
    return dict(n=[NS[0],NS[-1],NS.step],summary=summary,examples=failures)


if __name__=='__main__':
    print(vm.encode(run()))
