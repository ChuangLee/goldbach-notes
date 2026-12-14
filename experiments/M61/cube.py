"""One physical N per trade, one shift h. Select the least disjoint start in bit order."""
import json
from itertools import product
import numpy as np
from chain import POINT, close, lags
from trial import score, sieve, example


def cube():
    for bits in product(range(2),repeat=4):
        yield ''.join(map(str,bits)),tuple(u+j*(v-u) for u,v,j in zip(POINT,(3,2,2,1),bits))


def abstract():
    no,_ = close((3,2,2,2),(1,2,3))
    rows = []
    for bits,p in cube():
        if p==POINT:
            s = '110132'
        else:
            s = no[p]
        w = s.rjust(7,'2')
        assert len(w)==7 and lags(tuple(map(int,w)),4)==p and w.count('0')==int(p==POINT)
        rows.append([bits,p,w])
    return rows


def sample(p,N,h=210):
    lo = N//4
    x = np.arange(lo+(lo%2==0),lo+N//32-6*h,2)
    a,b,c,d = score(p,N,x,h,7,4)
    code = ((a.astype(np.int16)*8+b)*8+c)*8+d
    # This counterexample selects both sides by their true pair count.
    g = sum(p[x+i*h]&p[N-x-i*h] for i in range(7))
    used = set()
    rows = []
    for bits,q in cube():
        u,v,w,z = q
        candidates = x[(code==((u*8+v)*8+w)*8+z)&(g==int(q==POINT))]
        take = None
        for start in candidates.tolist():
            sites = range(start,start+h*7,h)
            if used.isdisjoint(sites):
                used.update(sites)
                take = example(p,N,[start],h,7)
                break
        rows.append(dict(bits=bits,candidates=len(candidates),take=take))
    return dict(N=N,rows=rows)


if __name__=='__main__':
    ns = range(2**25+98,2**25+129,2)
    p = np.frombuffer(sieve(ns[-1])[0],dtype=np.uint8)
    print(json.dumps(dict(words=abstract(),h=210,data=[sample(p,n) for n in ns]),separators=(',',':')))
