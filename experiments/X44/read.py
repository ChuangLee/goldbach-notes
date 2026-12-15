"""Regenerate X41 in a streaming order, then change only the final arithmetic."""
import hashlib
import json
from math import isqrt, log2
from pathlib import Path
import struct
import subprocess
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'X41'))
from characters import bits, insert, null, primes_upto

PLAN = json.loads((HERE/'plan.json').read_text())
X41 = {r['B']:r for r in json.loads((HERE.parent/'X41'/'characters.json').read_text())}
CROSS = [(i,j) for j in range(1,7) for i in range(j)]
MISSES = (17608,62202,122662)


def select(B):
    limit = 3*B//4
    z=1
    while (z+1)**3<=limit:
        z+=1
    U=(limit-1)//(z+1)
    # Sieve two disjoint bands only, never the tested interval.
    small=primes_upto(max(U,isqrt(2*B)))
    inner=[p for p in range(z+1,U+1) if small[p]]
    start=B+1
    sieve=np.ones(B,dtype=bool)
    for p in range(2,isqrt(2*B)+1):
        if small[p]:
            sieve[(-start)%p::p]=False
    m=len(inner)+32
    mods=[int(i)+start for i in np.flatnonzero(sieve)[:m]]
    assert len(mods)==m and U<B//8
    span={}
    for q in inner:
        w=bits(np.array([pow(q,(p-1)//2,p)==p-1 for p in mods]))
        if q==inner[0]:
            root=w
        else:
            insert(span,w^root)
    xs=list(null(span,m))[:7]
    if B in X41:
        ref=X41[B]
        assert [hex(x) for x in xs]==ref['vectors_hex'][:7]
        assert (z,U,m,len(span))==(ref['z'],ref['U'],ref['columns'],ref['span'])
    return z,U,mods,xs,small,inner


def encode(B):
    z,U,mods,xs,small,inner=select(B)
    band=3*B//4
    word=np.zeros(band,dtype=np.uint8)
    # Each auxiliary prime flips the same subset of bits on its nonresidues.
    for h,ell in enumerate(mods):
        mask=sum(((x>>h)&1)<<i for i,x in enumerate(xs))
        if mask:
            a=np.arange(1,(ell+1)//2,dtype=np.int64)
            squares=(a*a)%ell
            word ^= mask
            word[squares[squares<band]] ^= mask
    assert np.unique(word[inner]).size==1
    word[:B//8+1]=0
    for p in range(2,z+1):
        if small[p]:
            word[::p]=0
    word=np.pad(word,(0,B-band))
    cols=[]
    union=0
    for x in xs:
        union |= x
        cols.append(union.bit_count())
    return word,dict(z=z,U=U,K=len(inner),m=len(mods),used_moduli=cols,
                     vectors_hex=[hex(x) for x in xs],
                     log2_modulus=[round(sum(log2(q) for i,q in enumerate(mods) if x>>i&1),1) for x in xs],
                     words_sha256=hashlib.sha256(word.tobytes()).hexdigest())


def convolutions(program,B,flags,pairs):
    assert all(len(f)==B and not f[::2].any() for f in flags)
    raw=struct.pack('=II',B,len(flags))+b''.join(f[1::2].astype(np.uint8).tobytes() for f in flags)
    raw+=struct.pack('=I',len(pairs))+np.array(pairs,dtype=np.uint32).tobytes()
    out=subprocess.run([str(program)],input=raw,stdout=subprocess.PIPE,check=True).stdout
    return np.frombuffer(out,dtype=np.uint32).reshape((len(pairs),B//4))


def columns(word):
    return [(word>>j)&1 for j in range(7)]


def measure(program,B,word):
    flags=columns(word)
    flags.extend((word&((1<<k)-1))!=0 for k in (1,2,3,6,7))
    pairs=CROSS+[(i,i) for i in range(7,len(flags))]
    counts=convolutions(program,B,flags,pairs)
    n=B//2+2+2*np.arange(B//4)
    C=counts[:len(CROSS)]
    def summary(a):
        z=int((a==0).sum())
        return dict(empty=z,first=int(n[a==0][0]) if z else None,
                    minimum=int(a.min()),at=int(n[a.argmin()]),maximum=int(a.max()))
    results={}
    for k in range(2,8):
        cuts=C[:k*(k-1)//2]
        zero=~cuts.any(axis=0)
        d={str(p):int((~(cuts%p).any(axis=0)).sum()) for p in (2,3,4,5,6,8)}
        if B in X41:
            assert d['2']==X41[B]['two_sided']['zero_by_width'][str(k)]
        results[k]=dict(cross_empty=int(zero.sum()),misses=d,
                        parity_only=d['2']-int(zero.sum()),
                        min_best=int(cuts.max(axis=0).min()),
                        first_parity_misses=n[~(cuts%2).any(axis=0)][:5].tolist())
    both={k:summary(a) for k,a in zip([1,2,3,6,7],counts[len(CROSS):])}
    details=[]
    sites=[v for v in MISSES if B//2<v<=B]
    sites+=results[7]['first_parity_misses'][:1]
    for N in sites:
        i=(N-B//2-2)//2
        p=C[:15,i]
        ix=np.flatnonzero(flags[0][1:N]&flags[1][N-1:0:-1])+1
        details.append(dict(N=N,counts=p.tolist(),odd=[int(t%2) for t in p],
                     first_pair=[int(ix[0]),int(N-ix[0])] if len(ix) else None,
                     nonzero_mod={str(j):int(np.count_nonzero(p%j)) for j in (3,4,5)}))
    # Direct integer checks at endpoints, minimum and any old parity miss.
    for N in sorted(set([B//2+2,B,int(n[C[0].argmin()])]+sites)):
        j=(N-B//2-2)//2
        for k,(a,b) in enumerate(pairs):
            exact=np.count_nonzero(flags[a][1:N]&flags[b][N-1:0:-1])
            assert counts[k,j]==exact
    return dict(cross=results,first_cross=summary(C[0]),union=both,
                examples=details),counts


def audit(program,B,word,signal):
    # Held back until all tests on the arithmetic words have finished.
    prime=primes_upto(B-1)
    prime[:B//8+1]=False
    prime[3*B//4:]=False
    assert not word[~prime].any()
    real=convolutions(program,B,[prime],[(0,0)])[0]
    assert np.all(real>=signal.max(axis=0)) and real.min()>0
    # In the null model give each known prime a uniform independent code.
    # For a given N the unordered pairs use disjoint vertices. N's may overlap.
    diag=(real%2).astype(int)
    r=(real//2).astype(int)
    assert np.array_equal(diag,prime[B//4+1:B//2+1])
    def log10_total(terms):
        maximum=float(terms.max())
        return round(maximum+float(np.log10(np.power(10.,terms-maximum).sum())),8)
    iid=dict(min_pairs=int(r.min()),
             log10_expected_support_misses=log10_total(r*np.log10(9/16)+diag*np.log10(3/4)),
             log10_expected_parity_error_bound=log10_total(-r*np.log10(4)))
    # Permute all seven-bit words on actual prime positions, retaining zeros.
    sham=word.copy()
    sham[prime]=np.random.default_rng(B+44).permutation(word[prime])
    assert np.array_equal(np.bincount(sham),np.bincount(word))
    alt=convolutions(program,B,columns(sham),CROSS)
    # Opening the screen for the first two bits: how often is the true pair
    # count nonzero but both endpoint labels fail to give a marked pair?
    sample={}
    for label,k in [('one',0),('two',1),('seven',4)]:
        a=signal[len(CROSS)+k]
        assert ((a%2)==(((word[B//4+1:B//2+1]&((1<<[1,2,3,6,7][k])-1))!=0).astype(int))).all()
        sample[label]=dict(prime_labelled=int((word&((1<<[1,2,3,6,7][k])-1)!=0).sum()),
                           representations=int(a.sum()),uncovered=int((a==0).sum()))
    return dict(primes_in_band=int(prime.sum()),true_min=int(real.min()),iid=iid,
                true_representations=int(real.sum()),visible=sample,
                shuffled_first_empty=int((alt[0]==0).sum()),
                shuffled_first_min=int(alt[0].min()),
                shuffled_parity_misses=[int((~(alt[:k*(k-1)//2]%2).any(axis=0)).sum()) for k in range(2,8)],
                shuffled_word_sha256=hashlib.sha256(sham.tobytes()).hexdigest())


def controls(program):
    # Literal zero, masked endpoint, equal nonzero column, and even contributions.
    B=256
    def one(at):
        w=np.zeros(B,dtype=np.uint8)
        for a,t in at.items():
            w[a]=t
        c=convolutions(program,B,[w&1,(w>>1)&1,w!=0],[(0,1),(2,2)])[:,(160-B//2-2)//2]
        return [int(c[1]),int(c[0]),int(c[0])%2]
    out=dict(no_pair=one({67:1,89:2}),code_zero=one({67:1,93:0}),
             one_column=one({67:1,93:1}),opposite=one({67:1,93:2}),
             even=one({67:1,93:2,71:1,89:2}))
    assert list(out.values())==[[0,0,0],[0,0,0],[2,0,0],[2,1,1],[4,2,0]]
    # Real prime supports. Suppress both endpoints of every represented pair
    # of a fixed target, keep all other words. This deletes that sum for all readers.
    p=primes_upto(B-1)
    p[:B//8+1]=False
    p[3*B//4:]=False
    original=p.copy()
    p[1:160] &= ~original[159:0:-1]
    i=(160-B//2-2)//2
    a,b=convolutions(program,B,[original,p],[(0,0),(1,1)])[:,i].tolist()
    assert a>0 and b==0
    return dict(synthetic_at_160=out,prime_center_before_after=[a,b])


if __name__=='__main__':
    assert __debug__
    program=Path(sys.argv[1]).resolve()
    output={'controls':controls(program),'bands':[]}
    for j in PLAN['reference']+PLAN['fresh']:
        B=2**j
        w,setup=encode(B)
        result,counts=measure(program,B,w)
        guard=audit(program,B,w,counts)
        output['bands'].append(dict(B=B,targets=B//4,setup=setup,observed=result,audit=guard))
        print(B,result['first_cross'],result['cross'][7]['misses']['2'],file=sys.stderr,flush=True)
    print(json.dumps(output,indent=1))
