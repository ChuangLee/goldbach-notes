"""Search with the entire labeled prime vector fixed. Independent of the holdout."""
from math import gcd,isqrt
from cube import SIX,cube,prime,witness
from paired import compare,factors,marks
import json

WORDS=cube(SIX)
RIGHT=[n for n,b in WORDS if b]
OTHER=[n for n,b in WORDS if not b]


def candidates(first,end,chunk=2**19):
    # N=4 mod 6 makes all four opposite rows multiples of 3.
    assert all(n%3==1 for n in OTHER)
    first+=(4-first)%6
    primes=[q for q in range(5,300) if prime(q)]
    for start in range(first,end,6*chunk):
        size=min(chunk,(end-start+5)//6)
        good=bytearray(b'\1')*size
        for p in primes:
            for a in {(n-start)*pow(6,-1,p)%p for n in RIGHT}:
                good[a::p]=bytes((size+p-1-a)//p)
        i=good.find(b'\1')
        while i>=0:
            N=start+6*i
            if all(prime(N-n) for n in RIGHT) and all(gcd(N,n)==1 for n in OTHER):
                yield N
            i=good.find(b'\1',i+1)


def kind(N):
    colors=set()
    for n in OTHER:
        for u,q,k in marks(N,factors(N-n)):
            if k=='C' or u*u>=N*3**24:
                colors.add(k)
        if len(colors)>1:
            return None
    return next(iter(colors),None)


def search(blocks=3):
    left=max(n for n,b in WORDS)*4//3+1
    for d in range(isqrt(left),isqrt(left)+blocks):
        seen={}
        for N in candidates(max(left,d*d),(d+1)**2):
            k=kind(N)
            if k:
                seen.setdefault((N%515,k),N)
                if (N%515,'C') in seen and (N%515,'B') in seen:
                    return [seen[N%515,t] for t in 'CB']
    raise ValueError('no collision found')


def report(pair):
    assert len({isqrt(N) for N in pair})==len({N%1545 for N in pair})==1
    assert all(3*n>=2*max(pair) and 4*n<3*min(pair) for n,b in WORDS)
    v=dict(N=pair,primes=SIX,rows=[n for n,b in WORDS],prime=[[b for n,b in WORDS]]*2,
           reflected=[[N-n for n,b in WORDS] for N in pair])
    out=[compare(v,j) for j in (0,1)]
    assert out[0]['CC']>0 and not out[0]['CB_after']
    assert out[1]['CB_after']>0 and not out[1]['CC']
    assert out[0]['CP']==out[1]['CP']==8
    return dict(bound=isqrt(pair[0]),residue515=pair[0]%515,
                prime=v['prime'][0],goldbach=[witness(N) for N in pair],data=out)


if __name__=='__main__':
    print(json.dumps(report(search()),indent=2))
