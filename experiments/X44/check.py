"""Independent replay. No NTT. The coverage pass only needs two saved vectors."""
from pathlib import Path
import json
import hashlib
from math import isqrt
import numpy as np

ROOT=Path(__file__).resolve().parent
CASES=[17608,62202,122662,536232]


def solve(vectors):
    piv={}
    for v in vectors:
        while v:
            j=v.bit_length()-1
            if j in piv:
                v ^= piv[j]
            else:
                piv[j]=v
                break
    return piv


def generators(cols,m):
    base=cols[0]
    rows=solve(v^base for v in cols[1:])
    free=[k for k in range(m) if k not in rows]
    out=[]
    for k in free:
        x=1<<k
        for t in sorted(rows):
            if (x&rows[t]).bit_count()&1:
                x+=1<<t
        assert len({(w&x).bit_count()%2 for w in cols})==1
        out.append(x)
    return out


def prime(p):
    return p>=2 and all(p%j for j in range(2,isqrt(p)+1))


def simple_bits(a):
    return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')


def verify(row):
    B,meta=row['B'],row['setup']
    z,U,m=meta['z'],meta['U'],meta['m']
    end=3*B//4
    assert z**3<=end<(z+1)**3 and U==(end-1)//(z+1) and U<B//8
    inner=[q for q in range(z+1,U+1) if prime(q)]
    assert m==len(inner)+32
    mods=[]
    p=B+1
    while len(mods)<m:
        if prime(p):
            mods.append(p)
        p+=2
    # No prime sieve on J before the held-back audit.
    ok=np.ones(end,dtype=bool)
    ok[:B//8+1]=False
    for d in range(2,z+1):
        ok[::d]=False
    places=np.flatnonzero(ok)
    qs=np.concatenate((np.array(inner),places))
    packed=np.zeros((m,(len(qs)+7)//8),dtype=np.uint8)
    for j,p in enumerate(mods):
        a=np.arange(1,(p+1)//2,dtype=np.int64)
        nonsquare=np.ones(p,dtype=np.uint8)
        nonsquare[a*a%p]=0
        packed[j]=np.packbits(nonsquare[qs],bitorder='little')
    # Reconstruct the original seven vectors from the full kernel.
    data=np.unpackbits(packed,axis=1,bitorder='little')[:,:len(inner)]
    cols=[simple_bits(v) for v in data.T]
    vectors=generators(cols,m)
    assert [hex(v) for v in vectors[:7]]==meta['vectors_hex']
    fs=[]
    for x in vectors:
        ids=[j for j in range(m) if (x>>j)&1]
        out=np.unpackbits(np.bitwise_xor.reduce(packed[ids],axis=0),bitorder='little')
        assert np.all(out[:len(inner)]==out[0])
        f=np.zeros(B,dtype=np.uint8)
        f[places]=out[len(inner):len(qs)]
        fs.append(f)
    digest=hashlib.sha256(sum(f<<i for i,f in enumerate(fs[:7])).tobytes()).hexdigest()
    assert digest==meta['words_sha256']
    # Exact Boolean sumset as a union of translates, indexed by N/2.
    # With a=2i+1 and b=2j+1, N/2=i+j+1.
    odd=simple_bits(fs[1][1::2])
    needed=((1<<(B//4))-1)<<(B//4+1)
    shifts=0
    for a in np.flatnonzero(fs[0]):
        needed &= ~(odd<<((int(a)+1)//2))
        shifts+=1
        if not needed:
            break
    assert not needed
    minimum=row['observed']['first_cross']
    n=minimum['at']
    assert int(np.count_nonzero(fs[0][1:n]&fs[1][n-1:0:-1]))==minimum['minimum']
    details=[]
    for n in CASES:
        if not B//2<n<=B:
            continue
        a=[simple_bits(f[1:n]) for f in fs]
        b=[simple_bits(f[n-1:0:-1]) for f in fs]
        full=[[(x&y).bit_count() for y in b] for x in a]
        assert all(full[i][j]==full[j][i] for i in range(len(fs)) for j in range(len(fs)))
        ranks=[len(solve(sum((v%2)<<i for i,v in enumerate(row_[:k])) for row_ in full[:k]))
               for k in range(1,len(fs)+1)]
        assert ranks[6]==0 if n==536232 else ranks[6]>0
        i=(a[0]&b[1])
        t=(i&-i).bit_length()
        assert full[0][1]>0
        details.append(dict(N=n,first_pair=[t,n-t],prefix_ranks=ranks,
                            square7=[r[:7] for r in full[:7]],first_nonzero=next((k for k,x in enumerate(ranks,1) if x),None)))
    # Only now unmask all primes and compare to projected supports.
    true=np.ones(B,dtype=bool)
    true[:2]=False
    for p in range(2,isqrt(B-1)+1):
        if true[p]:
            true[p*p::p]=False
    true[:B//8+1]=False
    true[end:]=False
    covered=np.zeros(B,dtype=bool)
    gaps=[]
    for f in fs:
        covered |= f.astype(bool)
        assert not (covered&~true).any()
        gaps.append(int((true&~covered).sum()))
    for case in details:
        n=case['N']
        case['ordered_true']=int(np.count_nonzero(true[1:n]&true[n-1:0:-1]))
        assert all(true[q] for q in case['first_pair'])
    return dict(B=B,kernel=len(vectors),targets=B//4,left_translates=shifts,
                empty=needed.bit_count(),invisible_primes=gaps,first_exact=next((j+1 for j,n in enumerate(gaps) if not n),None),exceptions=details)


if __name__=='__main__':
    assert __debug__
    bands=json.loads((ROOT/'results.json').read_text())['bands']
    assert [b['B'] for b in bands]==[2**k for k in range(12,21)]
    print(json.dumps([verify(b) for b in bands],indent=1))
