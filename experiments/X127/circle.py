"""A triangle without directed pair bias. Exact arithmetic, no dependencies.
Each record is a separate periodic drive with its own stationary traces.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb
from decimal import Decimal as D, localcontext
from importlib import import_module
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / 'drift'))
u, v = import_module('return').compare(1)
N = len(u)
edges = ('XY','YZ','ZX')


def play(left,right):
    for w,order in ((left,'XYZ'),(right,'ZYX')):
        for r in range(3):
            yield w.translate(str.maketrans('XYZ',order[r:]+order[:r]))


def pairs(words):
    return Counter((i,w[n-d],d) for w in words for n,i in enumerate(w)
                   for d in range(1,N+1))


def poly(words,i,j):
    return Counter((s,t) for w in words for n,c in enumerate(w) if c==j
                   for s in range(1,N+1) if w[n-s]==i
                   for t in range(1,N+1) if w[n-t]==j)


def signed(words,i,j):
    c = poly(words,i,j)
    c.subtract(poly(words,j,i))
    return {k:n for k,n in c.items() if n}


def value(c,a,b):
    return sum(v*a**s*b**t for (s,t),v in c.items())/((1-a**N)*(1-b**N))


def traces(words,i,j,a,b):
    total = 0
    for w in words:
        x = sum((d==i)*a**s for s,d in enumerate(w[::-1],1))/(1-a**N)
        y = sum((d==j)*b**s for s,d in enumerate(w[::-1],1))/(1-b**N)
        init = (x,y)
        for c in w:
            if c==j:
                total += x*y
            x,y = a*(x+(c==i)), b*(y+(c==j))
        assert init==(x,y)
    return total


def certificate(c):
    # Clear denominators at a=1/(1+x), b=1/(1+y).
    return [sum(n*comb(N-s,i)*comb(N-t,j) for (s,t),n in c.items())
            for i in range(N+1) for j in range(N+1)]


def calibrated(c,r):
    # Pfister and Gerstner, Tables 3,4, all-to-all full. A2 terms cancel.
    out = {}
    with localcontext() as ctx:
        ctx.prec = 50
        for source,ap,am,tx,ty in [('3','0.0062','0.00023',101,125),
                                   ('4','0.0067','0.0014',946,27)]:
            rows = []
            for dt in (2,10,50):
                a,b,e,f = [(-D(dt)/D(t)).exp() for t in ('16.8',ty,'33.7',tx)]
                pos,rev = [D(ap)*value(z,a,b)+D(am)*value(z,e,f) for z in (c,r)]
                assert pos>0
                rows.append(dict(ms=dt,forward=float(pos),rewind=float(rev)))
            out[source]=rows
    assert [t['rewind']>0 for t in out['4']]==[True,False,True]
    return out


def check():
    f,g = list(play(u,v)), list(play(v,u))
    rev = [w[::-1] for w in f]
    p = pairs(f)
    joined = ''.join(f)
    adj = Counter(a+b for a,b in zip(joined,joined[1:]+joined[:1]))
    assert (adj['XY'],adj['YX'])==(16,15)
    assert p==pairs(g)==pairs(rev)
    assert all(p[i,j,d]==p[j,i,d] for i,j,d in p)
    c,r = (signed(ws,'X','Y') for ws in (f,rev))
    for i,j in edges:
        assert signed(f,i,j)==signed(g,j,i)==c
        assert signed(rev,i,j)==r
    coeff = certificate(c)
    assert min(coeff)>=0 and max(coeff)>0
    # For equal decays, verify polynomial identities beyond their degree.
    for a in range(2*N+1):
        h = (2*a**5*(1-a)**6*(a+1)**2*(a*a+a+1)
             *(a**4-a**3+a*a-a+1)*(a**4+a**3+a*a+a+1)**2)
        for z,target in [(c,h*(1+a**3-a**4+a**6-a**7)),
                         (r,h*a*(a**7+a**4-a**3+a-1))]:
            assert sum(n*a**(s+t) for (s,t),n in z.items())==target
    readings=[]
    for a,b in [(F(1,2),F(1,2)),(F(9,10),F(9,10)),(F(1,3),F(2,3))]:
        vals = []
        for words,z in ((f,c),(rev,r)):
            delta = traces(words,'X','Y',a,b)-traces(words,'Y','X',a,b)
            assert value(z,a,b)==delta
            vals.append(str(delta))
        readings.append(dict(a=str(a),b=str(b),forward=vals[0],rewind=vals[1]))
    assert F(readings[0]['rewind'])<0<F(readings[1]['rewind'])
    return dict(words=f, other=g, tables=calibrated(c,r), pair_totals=[sum(p[i,j,d] for d in range(1,N+1))
                for i,j in edges], positive_coefficients=sum(n>0 for n in coeff),
                readings=readings, numerators={name:[[s,t,n] for (s,t),n in sorted(z.items())]
                for name,z in [('forward',c),('rewind',r)]})


if __name__=='__main__':
    print(json.dumps(check(),ensure_ascii=False))
