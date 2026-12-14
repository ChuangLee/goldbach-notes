"""Odd cofactor cycles with one fixed sum. Local replay, not an asymptotic test."""
from fractions import Fraction
import importlib.util
from math import gcd,prod
import json
from pathlib import Path

here=Path(__file__).parent
spec=importlib.util.spec_from_file_location('rectangle25',here/'rectangle.py')
rect=importlib.util.module_from_spec(spec)
spec.loader.exec_module(rect)


def numerators(q,r):
    a,b,c=q
    A,B,C=r
    return [b*c-A*c+A*B, a*c-B*a+B*C, a*b-C*b+C*A]


def residue(k):
    """Congruences on labels mod k^2 ensuring primitive division at every p|k."""
    if type(k) is not int or k<1 or k%2==0:
        raise ValueError('k must be positive and odd')
    if k==1:
        return dict(modulus=1,q=[0]*3,r=[0]*3)
    B=k+2
    return dict(modulus=k*k,q=[1,k*k-1,1],r=[1,B,pow(B,-1,k*k)])


def cycle(N,u,q,r):
    t=len(u)
    if t<3 or len(set(u))!=t or len(q)!=t or len(r)!=t or N<4 or N%2:
        raise ValueError('simple cycle on at least three cofactors')
    if not all(rect.inv.mirror.sieve.prime(p) for p in set(q)|set(r)):
        raise ValueError('nonprime label')
    pairs=[]
    for i in range(t):
        j=(i+1)%t
        if rect.inv.recover(N,u[i],u[j])!=(q[i],r[i]):
            raise ValueError('incompatible inverse labels')
        n=u[i]*q[i]
        if gcd(n,N)!=1 or n+u[j]*r[i]!=N:
            raise ValueError('nonprimitive sum')
        pairs.append((n,N-n))
    words=[''.join(rect.local_mark(N,U,p) for p in sorted((q[i],r[i-1])))
           for i,U in enumerate(u)]
    delta=prod(q)-(-1)**t*prod(r)
    if delta%N or (delta//N)%2!=t%2:
        raise ArithmeticError('cycle multiplier failed')
    parity=[len(rect.inv.mirror.sieve.factor(x))%2 for x in u]
    same=[i for i in range(t) if parity[i]==parity[(i+1)%t]]
    if len(same)%2!=t%2:
        raise ArithmeticError('parity coloring failed')
    return dict(N=N,u=u,q=q,r=r,k=delta//N,words=words,omega_parity=parity,
                pairs=[list(p) for p in pairs],same_parity=same)


def triangle(q,r):
    nums=numerators(q,r)
    k=gcd(*nums)
    total=prod(q)+prod(r)
    if not k or total%k:
        raise ValueError('no integral triangle')
    return cycle(total//k,[x//k for x in nums],q,r)


def report():
    s=Fraction(45,1000)*Fraction(78,10)+Fraction(12,100)
    assert s<Fraction(1,2)
    return dict(level_exponent=str(s),BV_room=str(Fraction(1,2)-s),
                samples=[triangle([7,11,17],[29,19,47]),triangle([7,11,19],[31,23,41])])


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
