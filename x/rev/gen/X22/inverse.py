"""Sparse directed table for X22. Uses only one inverse per unordered pair.

Input of CLI: a JSON list of [cofactor, prime, weight] with cofactor > sqrt(N)
and prime < sqrt(N). The table may be any subset; no sieve claim is tested.
"""
import argparse
from fractions import Fraction as Q
import importlib.util
import itertools
import json
from math import gcd,prod
from pathlib import Path

spec = importlib.util.spec_from_file_location('x22_shape',Path(__file__).with_name('mirror.py'))
mirror = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mirror)


def labels(N, factors, k=24, s=12, inv=10**6):
    """Practical cutoff u>sqrt(N) instead of deleting a full short prefix."""
    mirror.bounds(k,s,inv)
    n = prod(factors)
    if N<4 or N%2 or not 1<=n<N or not all(mirror.sieve.prime(p) for p in set(factors)):
        raise ValueError('need prime factors of a positive n<N and an even N')
    if not factors or gcd(n,N)>1:
        return []
    r = min(factors)
    out = []
    for q in sorted(set(factors)):
        u = n//q
        if q<=r or u*u<=N or q**k<=N or not mirror.power_le(q,inv,N,inv//2-1):
            continue
        if q*q*r**(2*s)>N:
            out.append((u,q,'C'))
        elif q*q*r**(4*s)>N:
            out.append((u,q,'B'))
    return out


def weight(labels, balanced=False):
    """If balanced, count every retained mark before the graph is formed."""
    labels = list(labels)
    c = sum(k=='C' for _,_,k in labels)
    b = sum(k=='B' for _,_,k in labels)
    if c+b!=len(labels) or (balanced and not b):
        raise ValueError('invalid label or zero reference mass')
    tau = Q(c,b) if balanced else Q(0)
    return [(u,q,1 if k=='C' else -tau) for u,q,k in labels if k=='C' or balanced]


def recover(N,u,v):
    """Simultaneously recover q=N/u mod v and q'=N/v mod u, else None."""
    if N<4 or N%2 or min(u,v)<=1 or min(u,v)**2<=N:
        raise ValueError('each cofactor must be strictly above sqrt(N)')
    if gcd(u,v)!=1 or gcd(N,u*v)!=1:
        return None
    q = N*pow(u,-1,v)%v
    if not 0<u*q<N:
        return None
    return q,(N-u*q)//v


def trace(N,rows):
    """Trace of the square, with an independent check by reflecting products."""
    if N<4 or N%2:
        raise ValueError('need an even N >= 4')
    table,by_n = {},{}
    for u,q,a in rows:
        n = u*q
        if (u<=1 or u*u<=N or q*q>=N or n>=N or gcd(N,n)!=1
                or not mirror.sieve.prime(q) or mirror.sieve.prime(u)):
            raise ValueError('invalid product or cofactor')
        if q in table.setdefault(u,{}):
            raise ValueError('duplicate label')
        table[u][q] = Q(a)
        by_n[n] = by_n.get(n,0)+Q(a)
    total = Q(0)
    cycles = []
    for u,v in itertools.combinations(sorted(table),2):
        hit = recover(N,u,v)
        if hit is None:
            continue
        q,r = hit
        if q in table[u] and r in table[v]:
            contribution = 2*table[u][q]*table[v][r]
            total += contribution
            cycles.append([u,v,q,r,str(contribution)])
    direct = sum((x*by_n.get(N-n,0) for n,x in by_n.items()),Q(0))
    if total!=direct:
        raise ArithmeticError('reflection and inverse sum differ')
    return dict(trace=str(total),direct=str(direct),cycles=cycles)


def rectangles(N, left, right):
    """Count all 4-cycles two ways for separated prime sets of small product."""
    left,right = list(left),list(right)
    def prepare(side):
        marks,counts,primes = {},{},set()
        for u,q in side:
            if (u<=1 or u*u<=N or q*q>=N or u*q>=N or gcd(u*q,N)!=1
                    or not mirror.sieve.prime(q)):
                raise ValueError('invalid label')
            if q in marks.setdefault(u,set()):
                raise ValueError('duplicate label')
            marks[u].add(q)
            counts[u*q] = counts.get(u*q,0)+1
            primes.add(q)
        return marks,counts,primes
    a,aa,A = prepare(left)
    b,bb,B = prepare(right)
    if A&B or (max(A,default=0)*max(B,default=0))**2>=N:
        raise ValueError('need disjoint prime sets with product below sqrt(N)')
    def choose2(n):
        return n*(n-1)//2
    adj = {u:set() for u in a}
    for u,v in itertools.product(a,b):
        hit = recover(N,u,v)
        if hit and hit[0] in a[u] and hit[1] in b[v]:
            adj[u].add(v)
    cycles = sum(choose2(len(adj[u]&adj[w])) for u,w in itertools.combinations(a,2))
    slots = sum(choose2(h)*choose2(bb.get(N-n,0)) for n,h in aa.items())
    if cycles!=slots:
        raise ArithmeticError('rectangle not explained by repeated marks')
    return dict(edges=sum(map(len,adj.values())),cycles=cycles,repeated=slots)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('N',type=int)
    parser.add_argument('rows',type=argparse.FileType('r'))
    args = parser.parse_args()
    print(json.dumps(trace(args.N,json.load(args.rows)),indent=2))
