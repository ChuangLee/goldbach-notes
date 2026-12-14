"""Exact residual prices. Verify saved certificates in stdlib. --search needs NumPy."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import sys

from chain import flags
from support_price import support, choose

HERE = Path(__file__).resolve().parent


def basis(k):
    return [(u,v) for u,v in product(range(1<<k),repeat=2) if not u&v]


def values(x,y,terms):
    return [int(x&u==u and y&v==v) for u,v in terms]


def solve(words,k):
    import numpy as np
    # Maximize signed G with total absolute mass <= 1, all allowed moments zero.
    # Dictionary columns: positive and negative atoms, identity (shadow prices), RHS.
    terms = basis(k)
    n = len(terms)+1
    sites = sorted(words,key=lambda p:((p[0]^p[1]).bit_count(),p))
    cols = [[s*t for t in values(x,y,terms)]+[1,-s*(x&y).bit_count()]
            for x,y in sites for s in (1,-1)]
    count = len(cols)
    a = np.zeros((n+1,count+n+1),dtype=np.int64)
    a[:,:count] = np.array(cols).T
    a[:n,count:-1] = np.eye(n,dtype=np.int64)
    a[n-1,-1] = 1
    den = 1
    basic = [-1]*n

    def pivot(i,j):
        nonlocal den,a
        p = int(a[i,j])
        assert p>0
        # Fraction-free Gauss-Jordan. All entries are minors with a shared denominator.
        if a.dtype!=object and max(int(a.max()),-int(a.min()))>=1<<31:
            a = a.astype(object)
        row = a[i].copy()
        a = (a*p - a[:,j,None]*row)//den
        a[i] = row
        den = p
        basic[i] = j

    # Start with a basis of evaluations, plus the opposite sign of the first.
    # Only the first pair has positive mass. Drop dependent moment equations,
    # whose atom and RHS entries stay zero under all remaining pivots.
    for i in range(n-1):
        candidates = np.flatnonzero(a[i,:count]>0)
        if len(candidates):
            pivot(i,int(candidates[0]))
        else:
            assert not a[i,:count].any() and not a[i,-1]
    pivot(n-1,basic[0]^1)
    lex = [b for b in basic if b>=0]
    assert min(a[:n,-1])>=0
    while True:
        j = int(a[n,:count].argmin())
        if a[n,j]>=0:
            break
        ids = np.flatnonzero(a[:n,j]>0)
        # Lexicographic ratio test using infinitesimal positive weights on the initial basis.
        for col in [-1]+lex:
            if len(ids)==1:
                break
            p = min(ids,key=lambda i:Fraction(int(a[i,col]),int(a[i,j])))
            ids = [i for i in ids if int(a[i,col])*int(a[p,j])==int(a[p,col])*int(a[i,j])]
        pivot(ids[0],j)
    weights = [[*terms[i],int(a[n,count+i])] for i in range(n-1) if a[n,count+i]]
    atoms = [[*sites[j//2],int(a[i,-1])*(-1)**(j%2)] for i,j in enumerate(basic) if a[i,-1]]
    return dict(den=den,error=int(a[n,-1]),weights=weights,atoms=atoms)


def verify(c,words,k):
    # No tableau assumptions. A single common denominator for both witnesses.
    den,err = c['den'],c['error']
    assert type(den) is type(err) is int and den>0 and err>=0
    assert all(type(v) is int for row in c['weights']+c['atoms'] for v in row)
    assert all(0<=u<1<<k and 0<=v<1<<k and not u&v for u,v,_ in c['weights'])
    def residual(x,y):
        return den*bin(x&y).count('1')-sum(w for u,v,w in c['weights'] if x&u==u and y&v==v)
    assert max(abs(residual(x,y)) for x,y in words)==err
    atoms = c['atoms']
    assert all((x,y) in words for x,y,w in atoms)
    assert sum(abs(w) for x,y,w in atoms)==den
    assert sum(w*bin(x&y).count('1') for x,y,w in atoms)==err
    # Use full mixed projections to check annihilation, independently of the monomial basis.
    for t in range(1<<k):
        signed = Counter()
        for x,y,w in atoms:
            signed[choose(x,y,t)] += w
        assert not any(signed.values())
    return Fraction(err,den)


def main(search=False):
    data = json.loads((HERE/'price.json').read_text())
    stored = {} if search else json.loads((HERE/'exact.json').read_text())['certs']
    ps = flags(max(r['N'] for r in data['data']))
    hist = Counter()
    certs = {}
    for row in data['data']:
        N = row['N']
        upper = Fraction(row['upper'])
        if row['exact']:
            hist[str(upper)] += 1
            continue
        assert len(row['independent']) < 1<<(data['k']-1)
        w,_ = support(ps,N,data['k'],data['h'])
        c = solve(w,data['k']) if search else stored[str(N)]
        val = verify(c,w,data['k'])
        assert val<upper
        hist[str(val)] += 1
        certs[str(N)] = c
    return dict(solved=len(certs),histogram=hist,certs=certs)


if __name__=='__main__':
    print(json.dumps(main('--search' in sys.argv),separators=(',',':')))
