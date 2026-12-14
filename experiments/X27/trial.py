"""Frozen X26 readout. First array and separate adversarial search.

Only prime tests below 2**64 are supported by the deterministic witness list.
The final integers are checked separately with Pratt certificates and divisors.
"""
from collections import Counter
import hashlib
from itertools import product
import json
from math import isqrt,prod
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'x/kg'))
import weave

STRIPS=(3,11,33)


def read(path):
    return json.loads(path.read_bytes())


def rule():
    f=read(HERE/'frozen.json')
    source=(ROOT/f['src']).read_bytes()
    assert hashlib.sha256(source).hexdigest()==f['sha256']
    src=next(p for p in json.loads(source)['programs'] if p['word']==f['word'])
    winner=src['signatures']['1']
    assert f['g']==winner['g'] and f['m']==winner['m']==515 and f['other_residues']==0
    return f


def prime(n):
    if n<2:
        return False
    if n>=2**64:
        raise ValueError('outside deterministic primality range')
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0:
            return n==p
    s=0
    d=n-1
    while d%2==0:
        s+=1
        d//=2
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:
            continue
        x=pow(a,d,n)
        if x in (1,n-1):
            continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:
                break
        else:
            return False
    return True


def next_two(n):
    ans=[]
    while len(ans)<2:
        n+=1
        if prime(n):
            ans.append(n)
    return ans


def array():
    f=rule()
    groups=[next_two(t) for t in f['first']['start']]
    a,b,c,d=groups
    out=[]
    for x,y,z in product((0,1),repeat=3):
        factors=(3,11,a[x],b[y],c[z],d[x^y^z])
        out.append((prod(factors),y^z,factors))
    out.sort()
    top=out[-1][0]
    h,k=f['first']['ratio']
    N=2*((h*top+2*k-1)//(2*k))
    assert 4*out[-1][0]<3*N and 3*out[0][0]>=2*N
    return groups,N,out


def edges(data,D):
    """Same unordered pairs as weave.pairs, enumerating divisors of known squarefree rows."""
    out=[]
    for a in STRIPS:
        for i,(n,_,factors) in enumerate(data):
            if prod(factors)!=n or len(set(factors))!=len(factors) or n%a:
                raise ValueError('invalid factor list')
            rest=[p for p in factors if a%p]
            if prod(rest)*a!=n:
                raise ValueError('incompatible strip')
            divisors=sorted(prod(p for p,b in zip(rest,word) if b)
                            for word in product((0,1),repeat=len(rest)))
            for d in divisors:
                e=n//(a*d)
                if d<=e<=D:
                    out.append((a,i,d,e))
    return out


def read_edges(e,n,f):
    one=set(f['g'])
    g=lambda u:int(u%f['m'] in one)
    hist=[[0,0] for _ in range(n)]
    for _,i,d,v in e:
        hist[i][g(d)^g(v)]+=1
    return hist


def colors(N,data):
    return [int(not prime(N-n)) for n,_,_ in data]


def first():
    groups,N,data=array()
    D=isqrt(N)
    e=edges(data,D)
    blind=weave.blind(e,STRIPS,len(data))
    assert isinstance(blind,list)
    b=weave.solve(blind,len(data))
    assert b['free']==1
    target=[y for _,y,_ in data]
    assert b['ones']==[i for i,t in enumerate(target) if t]
    hist=read_edges(e,len(data),rule())
    return dict(groups=groups,N=N,bound=D,rows=[n for n,_,_ in data],split=target,
                edges=len(e),by_strip=[sum(a==s for a,*_ in e) for s in STRIPS],
                free=b['free'],hist=hist,conflicts=[i for i,h in enumerate(hist) if min(h)],
                truth=colors(N,data))


def stress():
    _,N,data=array()
    D=isqrt(N)
    m=rule()['m']
    first=[x[1] for x in data]
    stored={}
    checked=Counter()
    # Search after the prescribed exposure, retaining the very same row set and cutoff.
    for a in range(N,(D+1)**2,2):
        # The two sides of the split must be all prime or all composite.
        bit=int(not prime(a-data[0][0]))
        if any(prime(a-n)==bool(y^bit) for n,y,_ in data[1:]):
            continue
        checked[bit]+=1
        other=stored.get((a%m,1-bit))
        if other is not None:
            v=[other,a]
            assert all(3*n>=2*a and 4*n<3*other for n,_,_ in data)
            assert all(isqrt(x)==D for x in v)
            assert colors(other,data)==[i^(1-bit) for i in first]
            assert colors(a,data)==[i^bit for i in first]
            return dict(N=v,bound=D,offset=a-other,modulus=m,residue=a%m,
                        found=[checked[i] for i in range(2)],tried=(a-N)//2+1,
                        truth=[colors(x,data) for x in v],
                        reflected=[[x-n for n,_,_ in data] for x in v])
        stored.setdefault((a%m,bit),a)
    raise ValueError('no reversal in this cutoff block')


if __name__=='__main__':
    print(json.dumps(dict(first=first(),stress=stress()),indent=2))
