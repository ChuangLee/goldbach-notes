"""One real quartet as an extremal trade, a secret bit and a correctable pair.

Inputs to this audit include the labels. The choice before the read is replicated
by blindapp/sealed.py without these labels. Nothing in this audit feeds that choice.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import json
import sys
ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'blindapp'))
from audit import sieve,table,audit_table,marginal_view,excesses
import blind

LABELS = (0,1,3,5,7)  # 0=P
WIN = (1,7,3)
N = 131358


def cost(counts):
    # Complete 5 x 5. Every pure pattern is in a star or 2 x 3 or its transpose.
    # Conversely each entire shape is achieved with the complement of rank 2.
    assert set(counts) == set(product(LABELS,repeat=2))
    offers = []
    for r,s in [(1,5),(5,1),(2,3),(3,2)]:
        for a,b in product(combinations(LABELS,r),combinations(LABELS,s)):
            offers.append((sum(counts[i,j] for i,j in product(a,b)),a,b))
    mass,a,b = max(offers)
    n = sum(counts.values())
    return dict(raw=n, saved=mass, shape=[list(a),list(b)], extra=n-mass)


def col(z):
    # z is a short Gaussian-integer vector with implicit first coordinate one.
    # Return the d^2 real coordinates of (1,z)(1,z)*.
    vec = [1]+list(z)
    out = [int((x*x.conjugate()).real) for x in vec]
    for i,j in combinations(range(len(vec)),2):
        h = vec[i]*vec[j].conjugate()
        out.extend([int(h.real),int(h.imag)])
    return out


def complete(typ, cycle):
    """Construct ten diagonal errors on all 2,170 sites by 100 small vectors."""
    size = isqrt(len(typ)-2)+1
    d = size-1
    basis = {}
    prime = 1000000007
    def extend(v):
        w = col(v)
        for i in range(len(w)):
            a = w[i]%prime
            if not a:
                continue
            if i not in basis:
                inv = pow(a,-1,prime)
                basis[i] = [x*inv%prime for x in w]
                return True
            w = [(x-a*y)%prime for x,y in zip(w,basis[i])]
        return False
    def candidates():
        u = [0]*d
        yield u
        for j,a in product(range(d),(1,-1,1j)):
            v = u[:]
            v[j] = a
            yield v
        for j,k in combinations(range(d),2):
            for a in (1,1j):
                v = u[:]
                v[j],v[k] = 1,a
                yield v
    vectors = {}
    for b,i,j in cycle:
        z = [(-1 if i else 1)+1j*(-1 if j else 1)]+[0]*(d-1)
        vectors[b,i,j] = z
        extend(z)
    assert len(basis)==3
    summands = [col(vectors[x]) for x in cycle]
    for weights in zip(*summands):
        assert sum(sign*a for sign,a in zip(cycle.values(),weights))==0
    # The trace on the relation support is constant; normalization preserves it.
    assert all(sum(row[:size])==3 for row in summands)
    remaining = iter(candidates())
    for x in typ:
        if x not in vectors:
            vectors[x] = next(v for v in remaining if extend(v))
    assert len(basis)==len(typ)-1==99
    assert (size-1)**2<len(basis)<=size**2
    # The replay file stores every amplitude, as sparse [index, Re, Im].
    return dict(order=size, real_rank=len(basis), vectors=[
        [*x,[[i,int(z.real),int(z.imag)] for i,z in enumerate([1]+vectors[x]) if z]]
        for x in typ])


def run():
    proof = json.loads((ROOT/'blindapp/proof.json').read_text())
    raw = table(N,sieve(N),True)
    pub = marginal_view(raw)
    plan = blind.regular(pub)
    assert plan['gap']==plan['slack']==plan['tail']==WIN
    all_cells = audit_table(raw)
    sizes = [cost(c) for c in all_cells]
    assert sum(row['extra'] for row in sizes)==1111
    t = excesses(pub)
    prices = [pub[b][1][i]+pub[b][2][j] for b,i,j in (plan['mass'],WIN)]
    assert prices == [161,161]
    won = [(b,i,j) for b,c in enumerate(all_cells) for i,j in c
           if i*j and c[i,j]>t[b]]
    assert won==[WIN]
    diff = {x:s for x,y,i,j,s in proof['cycle_positions']}
    labels = {x:(b,i,j) for b,block in enumerate(raw) for x,i,j in block}
    assert len(diff)==4 and sum(diff.values())==0 and set(diff.values())=={-1,1}
    delta = {labels[x]:s for x,s in diff.items()}
    for b,k in product(range(4),LABELS):
        assert not sum(s for (h,i,j),s in delta.items() if h==b and i==k)
        assert not sum(s for (h,i,j),s in delta.items() if h==b and j==k)
    cells = sorted({x for x in labels.values()})
    assert len(cells)==100
    def pairing(fun):
        return sum(F(s,2)*fun(i,j,b) for (b,i,j),s in delta.items())
    assert pairing(lambda i,j,b:int(i==j==0))==F(1,2)
    assert pairing(lambda i,j,b:int((b,i,j)==WIN))==F(1,2)
    assert pairing(lambda i,j,b:(1 if i else -1)*(1 if j else -1))==2
    assert [x for x in cells if x[1]*x[2] and x in delta]==[WIN]
    # Uniform upper bound on the distance of PP to the sum of marginals.
    assert {abs(int(i==j==0)-F(3-2*bool(i)-2*bool(j),4))
            for i,j in product(LABELS,repeat=2)}=={F(1,4)}
    return dict(n=N, costs=sizes, grid_extra=sum(x['extra'] for x in sizes),
                cells=len(cells), measurements=[36,99,100],
                hidden=[64,1,0], extra=[1111,0,0], raw_sites=len(labels),
                cycle=proof['cycle_positions'], goal_gap='1/2', best_error='1/4',
                prices=prices, win=WIN, order10=complete(cells,delta))


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True))
