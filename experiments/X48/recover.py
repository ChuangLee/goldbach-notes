"""If a one-anchor move stalls, reprice two complete parallel slices at once."""
from hashlib import sha256
from itertools import combinations
from math import isqrt,prod
from random import Random
from slices import solve
from tri import Sample, hist, fold
import json


def improve(s,axes):
    h=prod(axes);Q=[h//u for u in axes]
    out=s.p[:]
    traces=[]
    for u,band in enumerate(s.bands):
        H,C=hist(band,s,h)
        M=[0]*h
        for x in band:M[x%h]+=1
        V=H[:]
        def score():return sum(max(0,x-c) for x,c in zip(V,C))
        trace=[score()]
        rng=Random(48+u)
        for cycle in range(6):
            if trace[-1]==0:break
            for i in range(3):
                a,b,c=axes[i:]+axes[:i]
                key={(j%a,j%b,j%c):j for j in range(h)}
                assert len(key)==h
                rows=list(combinations(range(a),2))
                rng.shuffle(rows)
                for pair in rows:
                    if not any(V[x]>C[x] and x%a in pair for x in range(h)):continue
                    sel={(t,y,z):key[pair[t],y,z] for t in (0,1) for y in range(b) for z in range(c)}
                    vv,cc,mm=({k:v[j] for k,j in sel.items()} for v in (V,C,M))
                    w,price,potential,steps=solve(vv,cc,mm,b,c)
                    assert price<=sum(max(0,vv[k]-cc[k]) for k in vv)
                    for k,j in sel.items():V[j]=w[k]
            trace.append(score())
        traces.append(trace)
        for q in Q:assert fold(V,q)==fold(H,q)
        for t in [0,1]:
            for x in band:
                if s.p[x]!=t:continue
                out[s.n-x]=int(V[x%h]>0)
                V[x%h]-=out[s.n-x]
        assert not any(V)
        for q in Q:
            delta=[0]*q
            for x in band:delta[x%q]+=out[s.n-x]-s.p[s.n-x]
            assert not any(delta)
    final=sum(out[x]*out[s.n-x] for x in range(isqrt(s.n)+1,s.n//2))
    assert final==sum(t[-1] for t in traces)
    return dict(N=s.n,k=s.k,Q=Q,trace=traces,pairs=final,sha256=sha256(out).hexdigest())


if __name__=='__main__':
    print(json.dumps([improve(Sample(1048578,k),a) for k,a in [(8,[7,11,17]),(6,[9,11,13])]],indent=2))
