"""Two-bit weighted counts on disjoint quintets. All columns chosen before the sieve."""
from itertools import combinations
import json
import numpy as np
from blind import sets
from mod4 import five


def cross(a,b):
    # The only site-pair query. Each product has its factors at distinct sites.
    return (a[...,0]*b[...,1]+a[...,1]*b[...,0])%2


def score(V,s,eta=1,switched=()):
    # Inputs: site vectors (composite on the left, composite on the right).
    score = np.zeros(len(V),dtype=np.int64)
    for i,j in combinations(range(V.shape[1]),2):
        if i>=s:
            break
        w = (eta*(-1 if (i in switched) != (j in switched) else 1)) if j<s else 2
        score += w*cross(V[:,i],V[:,j])
    return score%4


def audit(V,s,q,eta=1,switched=()):
    # An alternative formula on the true diagonal, never used to generate q.
    core = V[:,:s]
    totals = core.sum(axis=1)
    g = (core.sum(axis=2)==0).sum(axis=1)
    other = V[:,s:].sum(axis=1)+V[:,list(switched)].sum(axis=1)
    x,y = totals.T
    z = x+y-s+g
    hidden = (eta*(x*y-z*z)+2*cross(totals,other))%4
    assert np.array_equal(q,hidden)
    bad = (2+(3 if s%2 else 0)*eta)%4
    assert np.all(g[q==bad]%2==1)
    return g


def trial(n):
    U,V,B,p = sets(n)
    rows = np.array(U[:len(U)//5*5]).reshape(-1,5)
    fields = np.zeros((n//32,2),dtype=np.int64)
    fields[np.array(V)-n//4,0] = 1
    fields[np.array(U)-n//4,1] = 1
    fields[np.array(B)-n//4,1] = 0
    data = fields[rows-n//4]
    # Compare lead pairs and wider cores on exactly the same partition.
    all_q = [score(data,s) for s in range(2,6)]
    true = np.frombuffer(p,dtype=np.uint8)
    actual = true[rows]&true[n-rows]
    first = None
    tests = []
    for s,q in enumerate(all_q,2):
        g = audit(data,s,q)
        assert np.array_equal(g,actual[:,:s].sum(axis=1))
        hit = q==(1 if s%2 else 2)
        assert np.all(g[hit]==1) if s==2 else np.all(g[hit]>=1)
        single = data[:,:s].sum(axis=(1,2))<s
        tests.append(dict(core=s,hits=int(hit.sum()),new_after_single=int((hit&~single).sum()),
                          odd=int((g%2).sum())))
        if s==2 and (hit&~single).any():
            j = int(np.flatnonzero(hit&~single)[0])
            first = dict(rows=rows[j].tolist(),q=int(q[j]),left=int(data[j,:2,0].sum()),
                         right=int(data[j,:2,1].sum()),actual=actual[j].tolist())
    # With the exact edge total, not just its residue, check the norm and price.
    e = sum(cross(data[:,i],data[:,j]) for i,j in combinations(range(5),2))
    x,y = data.sum(axis=1).T
    assert np.all(e==x*y-(x+y-5+actual.sum(axis=1))**2)
    assert np.all(e%4==all_q[-1])
    options = five()
    assert all(int(g) in options[int(k)] for k,g in zip(e,actual.sum(axis=1)))
    return dict(N=n,blocks=len(rows),actual=int(actual.sum()),tests=tests,first=first,
                all_edges=np.bincount(e,minlength=9).tolist())


if __name__=='__main__':
    print(json.dumps([trial((1<<24)+2*j) for j in range(1,17)],separators=(',',':')))
