"""Evaluate the frozen trees and the two directed lag plans on real translates."""
from hashlib import sha256
import sys
import json
import numpy as np
from chain import HERE, POINT

sys.path.insert(0,str(HERE.parent/'M54'))
from ghost import sieve


def plan(name,digest):
    raw = (HERE/name).read_bytes()
    assert sha256(raw).hexdigest()==digest
    return json.loads(raw)


FIRST = plan('plan.json','0766f34908bb1b6084c9a47041fb929f43acc55d537b520e9ac7a05908781696')
FOUR = plan('midplan.json','4bb4c144ae4f26ee0cc0596298a38b54d70617dde73ee729c3c7fc26e0a0ce52')


def pack(starts,weights,h,width):
    # Weighted interval scheduling in each residue class mod h.
    groups = {}
    for x,w in zip(starts.tolist(),weights.tolist()):
        groups.setdefault(x%h,[]).append((x,w))
    chosen = []
    for group in groups.values():
        dp = [0]
        prev = []
        j = 0
        for i,(x,w) in enumerate(group):
            while j<i and group[j][0]+h*width<=x:
                j += 1
            prev.append(j)
            dp.append(max(dp[-1],dp[j]+w))
        k = len(group)
        while k:
            if dp[k]>dp[k-1]:
                chosen.append(group[k-1])
                k = prev[k-1]
            else:
                k -= 1
    return sorted(chosen)


def score(p,N,starts,h,n,k):
    V = [1-p[starts+h*i] for i in range(n)]
    W = [1-p[N-starts-h*i] for i in range(n)]
    return [sum(V[i]*W[i+j] for i in range(n-j)) for j in range(1,k+1)]


def check(p,N,starts,n,h,bound):
    x = starts[:,None]+h*np.arange(n)
    g = (p[x]&p[N-x]).sum(axis=1)
    assert np.all(g>=bound)
    return int(g.sum())


def example(p,N,starts,h,n):
    if not len(starts):
        return None
    x = int(starts[0])
    rows = range(x,x+h*n,h)
    return dict(x=x,word=''.join(str(3-int(p[t])-2*int(p[N-t])) for t in rows),
                pairs=[[t,N-t] for t in rows if p[t] and p[N-t]])


def directed(p,N,x,h,n):
    A,B = score(p,N,x,h,n,2)
    extra = B.astype(int)-2*A.astype(int)
    use = extra>0
    packed = pack(x[use],extra[use],h,n)
    cell = x[(A%4==0)&(B%4==2)]
    actual = check(p,N,x[use],n,h,extra[use])
    for i in (1,3):
        assert np.all(p[cell+i*h]&p[N-cell-i*h])
    return dict(starts=len(x),hits=int(use.sum()),sum_local=int(extra[use].sum()),
                forced=sum(w for _,w in packed),actual_on_hits_with_repeats=actual,
                pooled=max(0,int(B.sum())-2*int(A.sum())),cell02=len(cell),
                example=example(p,N,x[use],h,n),example02=example(p,N,cell,h,n))


def trees(p,N,U):
    rows = U[:len(U)//5*5].reshape(-1,5)
    V,W = 1-p[rows],1-p[N-rows]
    a,b = [sum((V[:,i]*W[:,j])^(V[:,j]*W[:,i]) for i,j in tree)%4 for tree in FIRST['trees']]
    good = rows[(a==1)&(b==3)]
    both = (p[good]&p[N-good])
    assert np.all(both.sum(axis=1)==1) and np.all(both[:,0]|both[:,3])
    return dict(blocks=len(rows),hits=len(good),pos0=int(both[:,0].sum()),example=good[:1].tolist())


def midpoint(p,N,x,h,n):
    a,b,c,d = score(p,N,x,h,n,4)
    exact = (a==2)&(b==1)&(c==1)&(d==2)
    wide = (b==1)&(d==2)&(a+c<=3)
    assert not np.any(exact&~wide)
    check(p,N,x[wide],n,h,1)
    def report(mask):
        starts = x[mask]
        return dict(hits=len(starts),disjoint=len(pack(starts,np.ones_like(starts),h,n)),
                    example=example(p,N,starts,h,n))
    return dict(h=h,n=n,starts=len(x),point=report(exact),wide=report(wide),
                pool=[int(col.sum()) for col in (a,b,c,d)])


def run(q):
    # In each short interval the sieve cutoff stays fixed. All primality
    # queries are below the largest N. The final overlap is read only in audits.
    ns = range(q['base']+q['first'],q['base']+q['last']+1,q['step'])
    p,r = [np.frombuffer(v,dtype=np.uint8) for v in sieve(ns[-1])]
    q0 = 2
    while q0**5<=ns[0]:
        q0 += 1
    assert q0**5>ns[-1]
    out = []
    for N in ns:
        lo = N//4
        x = np.arange(lo+(lo%2==0),lo+N//32,2)
        def starts(h,n):
            return x[x+h*(n-1)<lo+N//32]
        if q is FIRST:
            h,n = q['shift'],q['width']
            U = x[(r[x]&r[N-x])>0]
            y = starts(h,n)
            good = np.logical_and.reduce([r[y+i*h]&r[N-y-i*h] for i in range(n)])
            out.append(dict(N=N,trees=trees(p,N,U),rough=directed(p,N,y[good],h,n),
                            odd=directed(p,N,y,h,n)))
        else:
            out.append(dict(N=N,rows=[midpoint(p,N,starts(h,n),h,n)
                                      for h in q['strides'] for n in q['lengths']]))
    return out


if __name__=='__main__':
    print(json.dumps(dict(first=run(FIRST),four=run(FOUR)),separators=(',',':')))
