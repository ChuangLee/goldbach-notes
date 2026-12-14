"""Independent finite verification. No imports from the search or from the graph."""
from collections import Counter
from functools import lru_cache
from math import gcd,isqrt,prod,lcm
from pathlib import Path
from fractions import Fraction
import json

HERE=Path(__file__).resolve().parent


def read(key):return json.loads((HERE/(key+'.json')).read_text())


def trial(n):return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


PR=[p for p in range(2,1100) if trial(p)]


def certificate(doc,extra=None):
    @lru_cache(None)
    def check(p):
        if p<=1000:return trial(p)
        g,F=doc['certificates'][str(p)]
        F=list(map(int,F))
        return (prod(F)==p-1 and pow(g,p-1,p)==1 and
                all(check(q) and gcd(pow(g,(p-1)//q,p)-1,p)==1 for q in set(F)))
    if extra is not None:
        assert all(check(p) for p in extra)
        return
    x,n=int(doc['x']),int(doc['N'])
    assert n==3*x+11 and sum(map(int,doc['split']))==n
    assert all(check(p) for p in [x,x+6,*map(int,doc['split'])])


def physical(n,x,E):
    """Enumerate all reduced centers and odd multiples for all labels with any chance."""
    H=[]
    for i,z in enumerate([x,n-x,x+6,n-x-6]):
        a=1+i%2
        t=3*z-a*n
        assert all(z%p for p in PR if p<=E)
        for q in PR:
            if q>E*(abs(t)+5*a) or z%q:continue
            for d in range(2,E+1):
                if d==3:continue
                for c in range(1,d):
                    if gcd(c,d)!=1:continue
                    high=(c*n+5*d)//(q*d)
                    if high>1 and high%2 and high*q*d>=c*n-5*d:
                        H.append([i,d,c,q,a*d*high-3*c*(z//q)])
    return sorted(H)


def check_cases():
    doc=read('primitive')
    valid=set()
    for case in doc['cases']:
        z=case['seed']
        a,E,c,K,p,q=(z[k] for k in ('a','E','c','K','p','q'))
        n=int(case['N'])
        x=(n-11)//3
        assert x%6==1 and 3*x+11==n and E*q*p>0
        assert gcd(a*E,3*c)==gcd(c,E)==1 and p!=q and trial(q) and trial(p)
        s=3-2*a
        H=physical(n,x,E)
        assert [a-1,E,c,q,s*K] in H and [a+1,E,c,p,-s*K] in H
        assert all(d==E and abs(k)>gcd((1+i%2)*d,3*b) for i,d,b,r,k in H)
        valid.add((a,E,c,K,q,p))
    assert len(valid)==len(doc['cases'])
    return valid


def verify_period():
    doc=read('period')
    certificate(doc)
    n,x,v,H,P=map(int,[doc[k] for k in ('N','x','v','H','P')])
    assert H==2*lcm(*range(1,48))*199*211 and 3*x+11==n
    assert doc['signature']==physical(n,x,47)
    assert 47*v-37*n==-95 and 47*(v+6)-37*n==187
    assert v%199==(v+6)%211==0
    assert n-x+v==int(doc['common_sum']) and (n-x+v)%(199*211)==0
    # For every prime above E, actually shift to the one position at which it divides
    # each source. Check whether a new center is touched without using the determinant.
    sets={}
    for q in PR:
        if q>987 or H%q==0:continue
        banned=set()
        for i,z in enumerate((x,n-x,x+6,n-x-6)):
            j=next(j for j in range(q) if (z+(1+i%2)*H*j)%q==0)
            N=n+3*j*H
            for d in range(2,48):
                if d==3:continue
                if any(gcd(b,d)==1 and abs((b*N)%(2*d*q)-d*q)<=5*d for b in range(1,d)):
                    banned.add(j)
                    break
        if banned:sets[str(q)]=sorted(banned)
    assert sets==doc['classes']
    assert P==prod(map(int,sets))
    assert all(0 not in B and 0<len(B)<int(p) for p,B in sets.items())
    A=prod(int(p)-len(B) for p,B in sets.items())
    assert A==int(doc['allowed']) and round(float(Fraction(A,P)),12)==doc['density']
    assert {str(k):v for k,v in Counter(map(len,sets.values())).items()}==doc['histogram']
    for key in ('twin','near'):
        r=doc[key]
        j=int(r['index'])
        N=n+3*j*H
        assert N==int(r['N']) and physical(N,x+j*H,47)==doc['signature']
        terms=[v for i in range(0,10,2) for v in (x+j*H+i,N-x-j*H-i)]
        Q=r.get('primes',r.get('divisors'))
        assert len(terms)==len(Q)==10 and all(1<p<u and trial(p) and u%p==0 for p,u in zip(Q,terms))
        if key=='twin':
            assert all((H*j)%p==0 for p in PR if p<=987)
            assert all(int(r['period'])*H%p==0 for p in Q)
    # A single orientation for the five rows survives every lift.
    for i,side,p in [(0,1,199),(2,0,3),(4,0,5),(6,1,211),(8,0,3)]:
        assert (n-x-i if side else x+i)%p==0 and H%p==0


@lru_cache(None)
def strip(a,d,j,r,second):
    # The source x is 1+6j. Set x modulo the label r so that r divides that endpoint.
    beta=11 if a==2 else 0
    bx=1+6*j
    site=a*bx+beta+second*6*(3-2*a)
    y=bx+6*d*((-site)*pow(6*d*a,-1,r)%r)
    n=3*y+11
    out=[]
    for b in range(1,d):
        if gcd(b,d)!=1:continue
        h=2*((b*n)//(2*d*r))+1
        if abs(d*r*h-b*n)<=5*d:
            u=a*y+beta+second*6*(3-2*a)
            out.append((b,a*d*h-3*b*(u//r)))
    return out


@lru_cache(None)
def domain(d):
    # A source prime <= E would give a proportional first hit.
    if d not in PR:return tuple(range(d))
    return tuple(j for j in range(d) if all(u%d for u in (6*j+1,6*j+7,12*j+13,12*j+7)))


def compatible(systems):
    """Choose one residue per level, using only pairwise CRT compatibility."""
    if not systems:return True
    d,U=min(systems,key=lambda t:len(t[1]))
    for u in U:
        rest=[]
        for e,V in systems:
            if e==d:continue
            common=gcd(d,e)
            W=[v for v in V if (u-v)%common==0]
            if not W:break
            if len(W)*common<e:rest.append((e,W))
        else:
            if compatible(rest):return True
    return False


def independently_possible(a,E,c,K,q,p):
    systems=[]
    s=3-2*a
    for d in range(E,1,-1):
        if d==3:continue
        good=[]
        for j in domain(d):
            A=strip(a,d,j,q,0)
            B=strip(a,d,j,p,1)
            if d==E:
                if ((c,s*K) not in A or (c,-s*K) not in B or
                    any(abs(k)<=gcd(a*d,3*b) for b,k in A+B)):continue
            elif A or B:continue
            good.append(j)
        if not good:return False
        if len(good)<d:systems.append((d,good))
    return compatible(systems)


def upper():
    # Invert the parameter order. Derive c from the two primes and the reversal.
    valid=set()
    for a in (1,2):
        for E in range(32,50):
            if E%3==0:continue
            for K in range(2,3*(a+3)):
                Q=[q for q in PR if q>E and q*K<=(11+5*a)*E]
                for q in Q:
                    for p in Q:
                        c,rem=divmod(K*(p+q)-6*a*E,18)
                        if rem or p==q or not 0<c<E or gcd(c,E)>1 or gcd(a*E,3*c)>1:continue
                        if max(abs(11*c-K*q),abs(7*c-K*p))>5*a*E:continue
                        key=(a,E,c,K,q,p)
                        if independently_possible(*key):valid.add(key)
    return valid


def square():
    d=read('square')
    r=read('period')
    H,x=int(r['H']),int(r['x'])
    assert [z['j'] for z in d['cases']]==[0,36,26,36+26]
    required=[]
    for z,mask in zip(d['cases'],['11','10','01','00']):
        y=x+z['j']*H
        N=3*y+11
        assert N==int(z['N']) and z['mask']==mask
        assert physical(N,y,47)==r['signature']
        assert (y-x)%prod(p for p in PR if p<=47)==0
        terms=[v for i in range(0,10,2) for v in (y+i,N-y-i)]
        assert len(z['factors'])==10
        for i,(u,f) in enumerate(zip(terms,map(int,z['factors']))):
            if i in (0,6) and mask[i//6]=='1':
                assert f==1
                required.append(u)
            else:assert 1<f<u and u%f==0
    certificate(d,required)


def main():
    if not __debug__:raise RuntimeError('use Python without -O')
    verify_period()
    square()
    valid=check_cases()
    other=upper()
    assert valid==other,(valid-other,other-valid)
    print('primitive templates',Counter((a,k) for a,d,c,k,q,p in valid))
    print('Lucas certificates, 118 residue sets and both controls verified')


if __name__=='__main__':main()
