"""Smaller arithmetic instance of the lift. No primality assumptions on the axes.
Choose a small separating prime by enumeration. Test auxiliaries at every local prime.
"""
from collections import Counter
from itertools import product,combinations
from math import prod
import json

from cube import primes


def local():
    k,K,J,h,W = 3,6,2,2,210
    R,U = 10**8,2**(K+1)
    count = J*2**k+1
    F = 8*W*prod(primes(count+1))
    A = F*R
    a = [F*(R+2**i) for i in range(K)]
    masks = list(product((0,1),repeat=k))
    axes = [[2*i+b for i,b in enumerate(bits)] for bits in masks]
    lead = [6*A**4-33*(A//8+j*F*U)*prod(a[i] for i in row)
            for j in range(J) for row in axes]+[6*A**4]
    assert len(set(lead))==count and min(lead)>0

    def rows(m):
        q = [x*m+1 for x in a]
        b = [A*m//8+1+j*F*U*(m-1) for j in range(J)]
        return [[33*u*prod(q[i] for i in row) for row in axes] for u in b],q,b

    _,q1,b1 = rows(1)
    names = [(prod(q1[i] for i in ids),sum(i%2 for i in ids)%2)
             for ids in combinations(range(K),2)]
    names += [(t*b1[0]*q1[i],i%2) for t in (1,3,11) for i in range(K)]
    Q = next(p for p in primes(5000) if p>W and all(x%p for x in q1) and
             len({v%p for v,_ in names})==len(names))
    g = {v%Q:c for v,c in names}
    m = 1+Q*71
    ns,q,bs = rows(m)
    assert len(set(sum(ns,[])))==count-1
    pool = [Counter(),Counter()]
    for j in range(J):
        for i,row in enumerate(axes):
            color = sum(masks[i])%2
            for t in (1,3,11):
                for left in row:
                    v = prod(q[z] for z in row if z!=left)
                    w = t*bs[j]*q[left]
                    assert g[v%Q]^g[w%Q]==color
                    pool[j^color][t,v%(W*Q),w%(W*Q)] += 1
    assert pool[0]==pool[1]
    total = count+Q-1
    ps = primes(total)
    Z = prod(ps)
    slopes = lead+[6*A**4+i*Z for i in range(1,Q)]
    assert len(set(slopes))==total
    locks = {}
    for p in ps:
        if W*Q%p==0:
            locks[p] = min(set(range(p))-{(n-b*h)%p for n in sum(ns,[])+[3] for b in (0,1)})
    for star in (0,1):
        # Build actual CRT coefficients in the N-coordinate, then reduce them back.
        constants = [0]*(Q-1)
        for p in ps:
            basis = (Z//p)*pow(Z//p,-1,p)
            roots = [r for r in range(p) if r!=locks[p]] if p in locks else [3-star*h]
            for i in range(Q-1):
                constants[i] -= roots[i%len(roots)]*basis
        for p in ps:
            roots = {(-v-(i+1)*Z*m**4)%p for i,v in enumerate(constants)}
            if p in locks:
                assert set(range(p))-roots=={locks[p]}
            else:
                assert roots=={(3-star*h)%p}
                if p<=count+1:
                    assert len(roots|{33%p,(33-h)%p})<p
                else:
                    assert count<p
    return dict(k=k,copies=J,trial_m=m,trial_modulus=Q,labels=len(g),paired_cells=len(pool[0]),
                forced=locks,auxiliary=Q-1,distinct_leads=len(slopes),primes_checked=len(ps),
                scope='local congruences and endpoint labels only')


if __name__=='__main__':
    print(json.dumps(local(),separators=(',',':')))
