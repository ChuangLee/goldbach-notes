"""Separate margins at x. Left flags at x+j*h, j=1..k, identify a cell."""
import json
import numpy as np
from scan import H, PLAN, layout, sieve

WIDTH = 18
HOLD = 12


def counts(keys,v,w,depth):
    return np.stack([np.bincount(keys,minlength=1<<depth),
                     np.bincount(keys[v==1],minlength=1<<depth),
                     np.bincount(keys[w==1],minlength=1<<depth)])


def signed(c):
    m,l,r = c
    return l+r-m


def positive(d):
    return int(np.maximum(d,0).sum())


def trial(N,p):
    x = layout(N)
    assert x[-1]+WIDTH*H < N//2
    key = np.zeros_like(x)
    for i in range(1,WIDTH+1):
        key = 2*key+p[x+i*H]
    # The feature key is sealed. Read two center columns separately.
    l = p[x]
    r = p[N-x]
    total = counts(key,l,r,WIDTH)
    rotated = counts(key,l,np.roll(r,1),WIDTH)
    train = x%H < H//2
    fit = counts(key[train],l[train],r[train],WIDTH)
    # PP is used only to score the retained information and check sharpness.
    truth = int((l*r).sum())
    overlap = np.bincount(key[(l&r)==1],minlength=1<<WIDTH)
    rows = []
    for k in range(WIDTH,-1,-1):
        m,a,b = total
        d = signed(total)
        on = signed(fit)>0
        pred = total-fit
        bound = positive(d)
        loss = int(np.minimum(overlap,overlap-d).sum())
        assert truth==bound+loss and np.all(overlap>=d)
        # Second upper bound on loss using only margins and no truth.
        gap = int((np.minimum(a,b)-np.maximum(d,0)).sum())
        assert 0<=loss<=gap
        rows.append(dict(k=k,keys=int((m>0).sum()),bound=bound,loss=loss,gap=gap,
                         repeat=positive(d[m>=2]),rotated=positive(signed(rotated)),
                         fit=positive(signed(fit)),test=int(signed(pred)[on].sum()),
                         test_size=int(pred[0,on].sum()),test_opt=positive(signed(pred))))
        if k==HOLD:
            # One strongest cell and the frozen test rule on the same address.
            best = int(d.argmax())
            witness = dict(key=format(best,'012b'),counts=total[:,best].tolist(),
                           train=fit[:,best].tolist(),test=pred[:,best].tolist(),
                           starts=x[(key>>(WIDTH-k))==best].tolist())
        if k:
            total,rotated,fit = [c.reshape(3,-1,2).sum(axis=2) for c in (total,rotated,fit)]
            overlap = overlap.reshape(-1,2).sum(axis=1)
    rows.reverse()
    for a,b in zip(rows,rows[1:]):
        assert a['bound']<=b['bound'] and a['gap']>=b['gap']
    return dict(N=N,size=len(x),truth=truth,witness12=witness,rows=rows)


def run():
    t = PLAN['N']
    ns = range(t['base']+t['from'],t['base']+t['to']+1,t['step'])
    p = sieve(ns[-1])
    return [trial(N,p) for N in ns]


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
