"""Four balanced residue tests of the planted two-sensor prediction."""
from collections import Counter
from math import isqrt
from pathlib import Path
import json,sys

import numpy as np

from late import other_side
from branches import factors,arithmetic
from border import sieve

HERE=Path(__file__).resolve().parent


def marked(P,B):
    # B is constant on this whole block. Mask all odd n with a factor >B.
    upper=len(P)-1
    mark=np.zeros(len(P),dtype=np.bool_)
    first=B+1+(B%2)
    for a in range(1,upper//first+1,2):
        mark[first*a::2*a]|=P[first:upper//a+1:2]
    return mark


def probe(P,big,N,j):
    # w=j+1 iff (2j+1)Q < N < (2j+3)Q. The endpoints cannot occur
    # because the odd multiple is odd and N is even.
    for s in range(j+1+(j%2),(4*j+8)//3,2):
        low=max(N//(2*s),N//(2*j+3),isqrt(N))+1
        high=min((2*N-1)//(3*s),(N-1)//(2*j+1))
        if high<low:
            continue
        # Need just one row. Stop at the first successful chunk.
        for i in range(low,high+1,16384):
            h=min(high+1,i+16384)
            Q=np.flatnonzero(P[i:h])+i
            Q=Q[P[N-s*Q]]
            for a in range(1,2*j+2,2):
                if s!=a and Q.size:
                    Q=Q[~big[N-a*Q]]
            if Q.size:
                return [N-s*int(Q[0]),int(Q[0]),s,j]


def check(N,row,primes):
    p,q,s,j=row
    B=isqrt(N)
    def last(v):
        t=1
        for a in primes:
            if a*a>v:
                break
            while v%a==0:
                v//=a
                t=a
        return max(t,v)
    assert N//3<p<N//2 and last(p)==p and q>B and last(q)==q
    assert p+s*q==N and (2*j+1)*q<N<(2*j+3)*q
    assert all(last(N-u*q)<=B for u in range(1,2*j+2,2) if u!=s)
    assert (last(N-p)==N-p)==(j==0)


def evaluate(N,ids):
    signal=lambda j:(int(j==0),int(j in [0,1]),int(j in [0,4]))
    bits=[signal(j) for j in ids]
    a=any(g!=f and x==u for g,x,y in bits for f,u,v in bits)
    b=any(g!=f and y==v for g,x,y in bits for f,u,v in bits)
    same=all((x==u)==(y==v) for g,x,y in bits for f,u,v in bits)
    both=len(bits)==4
    if both:
        # goal,other vs degree 1,degree 4
        assert 0 in ids and 1 in ids and 4 in ids
        assert [sum(z) for z in zip(bits[0],bits[3])]==[1,1,1]
        assert [sum(z) for z in zip(bits[1],bits[2])]==[0,1,1]
    for fail,impossible_modulus in [(a,3),(b,35),(not same,105)]:
        assert not fail or N%impossible_modulus
    assert not both or (N%3 and N%35)
    return dict(a=a,b=b,both=both,different=not same)


def window(e):
    low=2**e
    B=isqrt(low)
    upper=low+208
    assert isqrt(upper)==B
    P=sieve(upper)
    primes=list(map(int,np.flatnonzero(P[:B+1])))
    big=marked(P,B)
    late=np.flatnonzero(P[:(upper//11)+1])
    independent=factors(upper) if e<=18 else None
    counts=Counter()
    first=[]
    records=[]
    for N in range(low,upper+1,2):
        rows=[probe(P,big,N,j) for j in (0,1,4)]
        other=next((r for j in (2,3) if (r:=probe(P,big,N,j))),None)
        if other is None:
            other=other_side(P,big,N,B,late)
        rows.append(other)
        ids=[row[3] for row in rows if row]
        for row in rows:
            if row:
                check(N,row,primes)
        if independent is not None:
            leaves={b for w,b in arithmetic(N,independent).values() if w==1}
            assert [bool(r) for r in rows]==[0 in leaves,1 in leaves,4 in leaves,bool(leaves-{0,1,4})]
        g=evaluate(N,ids)
        counts.update(g)
        if not first and g['both']:
            first=[N,rows]
        records.append([N,rows,[k for k,v in g.items() if v]])
    print(e,counts,first,flush=True)
    return dict(power=e,counts=counts,first=first,records=records)


def main():
    results=[window(e) for e in (14,18,22,26)]
    path=HERE/'magnify.json'
    raw=json.dumps(results,sort_keys=True,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)


if __name__=='__main__':
    main()
