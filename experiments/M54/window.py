"""Frozen sweep on the next 16 even integers. Each step fixes its tuples from U alone."""
import json
from math import isqrt
import numpy as np
from ghost import sieve
from walk import signed
from cube import TO_CELLS, transform
from itertools import product


def choose(x, allowed, k, h):
    # x is sorted, zero based, in the physical interval.
    x = x[x < len(allowed)-(k-1)*h]
    for j in range(1,k):
        x = x[allowed[x+j*h]]
    left = set(x.tolist())
    keep = []
    for a in x.tolist():
        if a in left:
            keep.append(a)
            for j in range(1,k):
                left.discard(a+j*h)
    return np.array(keep,dtype=int)[:,None]+h*np.arange(k)[None,:]


def patterns(rows, V, B, include_all=False):
    active = [(1<<len(rows))-1]
    for x in rows.T:
        masks = [int.from_bytes(np.packbits(test[x],bitorder='little').tobytes(),'little')
                 for test in (V,B)]
        if include_all:
            masks.insert(0,-1)
        active = [a & m for a in active for m in masks]
    return [a.bit_count() for a in active]


def face_check(raw):
    a = np.array(transform(raw,TO_CELLS)).reshape((3,)*4)
    gap = -int(a[2,2,2,2])
    assert gap>0
    faces = [int(a.sum(axis=j)[2,2,2]) for j in range(4)]
    # One specified full word changes by exactly the deficit. Test the 16 corrections.
    fixes = 0
    for choice in product((1,2),repeat=4):
        alt = list(raw)
        i = sum(c*3**j for j,c in enumerate(choice))
        alt[i] += (-1)**choice.count(2)*gap
        fixes += int(min(transform(alt,TO_CELLS))>=0)
    return [faces,fixes]


def trial(n, prime, rough):
    i = n//4
    x = slice(i,i+n//32)
    y = slice(n-i,n-i-n//32,-1)
    allowed = rough[x]&rough[y]
    U = np.flatnonzero(allowed)
    V = ~prime[x]
    B = prime[y]
    results = []
    for k in (3,4):
        scores = []
        sizes = []
        controls = []
        for h in range(210,210*65,210):
            r = choose(U,allowed,k,h)
            values = patterns(r,V,B)
            scores.append(signed(values))
            sizes.append(len(r))
            if k==4 and scores[-1]<0:
                reads = patterns(r,V,B,include_all=True)
                assert transform(reads,TO_CELLS)[-1]==scores[-1]
                controls.append([h,*face_check(reads)])
        j = scores.index(min(scores))
        results.append(dict(k=k,at_5040=scores[23],negative=sum(s<0 for s in scores),
                            min=scores[j],h=210*(j+1),tuples=sizes[j],scores=scores,controls=controls))
    return dict(N=n,U=len(U),results=results)


def check():
    lo = 1<<26
    hi = lo+32
    assert not any(lo<d**5<=hi for d in range(1,1+isqrt(hi)))
    p,r = sieve(hi)
    return [trial(n,np.frombuffer(p,dtype=np.bool_),np.frombuffer(r,dtype=np.bool_))
            for n in range(lo,hi+1,2)]


if __name__ == '__main__':
    print(json.dumps(check(),separators=(',',':')))
