"""Target-aware test. The opposite weight P and the opposite mark F are distinct."""
from fractions import Fraction as Q
import importlib.util
import json
from itertools import product
from math import gcd,prod
from trial import ROOT,prime
from cube import cases
from proof import divisor

spec=importlib.util.spec_from_file_location('x25cut',ROOT/'x/rev/gen/X25/cut.py')
cut=importlib.util.module_from_spec(spec)
spec.loader.exec_module(cut)


def factors(n):
    if prime(n):
        return [n]
    d=divisor(n)
    return sorted(factors(d)+factors(n//d))


def marks(N,fs):
    n=prod(fs)
    assert gcd(n,N)==1 and 0<n<N
    r=min(fs)
    ans=[]
    for q in sorted(set(fs)):
        u=n//q
        if (q<=r or u*u<=N or q**24<=N or q*q*r**48<=N or
                not cut.rect.inv.mirror.power_le(q,10**6,N,499999)):
            continue
        ans.append((u,q,'C' if q*q*r**24>N else 'B'))
    return ans


def compare(v,j):
    N=v['N'][j]
    six=v['primes']
    left=list(product(six[:2],six[2:4],six[4:]))
    right=[factors(n) for n in v['reflected'][j]]
    edges=[]
    C=B=P=0
    by_row=[]
    for fs,gs,n,bit in zip(left,right,v['rows'],v['prime'][j]):
        assert prod(fs)==n and prod(gs)==N-n and bit==int(len(gs)==1)
        L=marks(N,fs)
        assert [k for u,q,k in L]==['C','C']
        P+=len(L)*bit
        R=marks(N,gs)
        by_row.append([sum(k==s for u,q,k in R) for s in ('C','B')])
        for (u,p,_),(w,q,k) in product(L,R):
            assert cut.rect.inv.recover(N,u,w)==(p,q)
            edges.append((u,w))
            C+=k=='C'
            B+=k=='B'
    # X25 counts both directions. Each row here is on the large side only.
    tau=Q(3,2)
    a=cut.evaluate(N,edges,tau)
    assert Q(a['reflection'])==2*(C-tau*B)
    deleted=len(a['deleted'])
    assert Q(a['retained'])==2*(C-tau*(B-deleted))
    return dict(N=N,factors=right,CB=by_row,CP=P,CC=C,CB_before=B,CB_after=B-deleted,
                fixed_tau=str(tau),both_orders={k:a[k] for k in ('reflection','retained','cut','W')})


if __name__=='__main__':
    print(json.dumps([compare(v,j) for v in cases() for j in (0,1)],indent=2))
