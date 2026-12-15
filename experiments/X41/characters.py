"""Choose a common quadratic character before reading any sums. NumPy + Python 3."""
import json
from math import isqrt
import numpy as np


def primes_upto(n):
    is_p = np.ones(n+1, bool)
    is_p[:2] = False
    for p in range(2,isqrt(n)+1):
        if is_p[p]:
            is_p[p*p::p] = False
    return is_p


def bits(values):
    return int.from_bytes(np.packbits(values,bitorder='little').tobytes(),'little')


def insert(pivots,v):
    while v:
        k = v.bit_length()-1
        if k not in pivots:
            pivots[k] = v
            return
        v ^= pivots[k]


def null(pivots,m):
    for j in range(m):
        if j not in pivots:
            x = 1<<j
            for k in sorted(pivots):
                x |= ((pivots[k]&x).bit_count()%2)<<k
            assert all((x&r).bit_count()%2==0 for r in pivots.values())
            yield x


def char_table(b,moduli):
    # Columns represent Legendre bits on all positive integers <= b.
    columns = []
    for ell in moduli:
        x = np.arange(1,(ell+1)//2,dtype=np.int64)
        s = np.ones(ell,dtype=bool)
        s[(x*x)%ell] = False
        s[0] = False
        columns.append(s[:b+1])
    return np.column_stack(columns)


def score(B,rough,signature):
    # Calculate for all N via intersections before the audit on right primality.
    allowed = rough & signature
    left = bits(primes_upto(B))
    right = bits(allowed[::-1])
    counts,miss = [],[]
    for n in range(B//2+2,B+1,2):
        lo=n//4+1
        num=((left&(right>>(B-n)))>>lo & ((1<<(n-2*lo+1))-1)).bit_count()
        counts.append(num)
        if num==0:
            miss.append(n)
    return dict(min=min(counts),max=max(counts),zeros=len(miss),example=miss[:5],
                total=sum(counts))


def two_sided(B,flags):
    # Fixed band on both ends. No prime mask for the left or the right.
    left=[bits(a) for a in flags]
    right=[bits(a[::-1]) for a in flags]
    pairs=[(i,j) for j in range(len(flags)) for i in range(j)]
    first=[0]*len(pairs)
    misses=[]
    least_single=B
    zeros=[]
    for n in range(B//2+2,B+1,2):
        shift=B-n
        count=(left[0]&(right[0]>>shift)).bit_count()
        least_single=min(least_single,count)
        if not count:
            zeros.append(n)
        for pos,(i,j) in enumerate(pairs):
            if (left[i]&(right[j]>>shift)).bit_count()%2:
                first[pos]+=1
                break
        else:
            misses.append(n)
    # The minimal prefix refers to this fixed order of the characters only.
    fail={k:B//4-sum(first[:k*(k-1)//2]) for k in range(2,len(flags)+1)}
    return dict(first_cross=first,zero_by_width=fail,all_zero_offdiag=misses[:10],
                single_integer_min=least_single,single_zeros=len(zeros),examples=zeros[:10])


def experiment(B):
    limit = 3*B//4
    z = 1
    while (z+1)**3<=limit:
        z+=1
    U=(limit-1)//(z+1)
    small=primes_upto(U)
    inner=[p for p in range(z+1,U+1) if small[p]]
    K=len(inner)
    m=K+32
    mods=[int(p) for p in np.flatnonzero(primes_upto(2*B)) if p>B][:m]
    assert len(mods)==m and inner and B//8>U
    # Solve using only small factor primes and B. No N, b or sum counts.
    smalltab = char_table(U,mods)
    matrix = {}
    for q in inner[1:]:
        insert(matrix,bits(smalltab[q]^smalltab[inner[0]]))
    vectors = list(null(matrix,m))[:8]
    vector = vectors[0]
    chosen=[i for i in range(m) if vector>>i&1]
    for q in inner:
        assert (bits(smalltab[q])&vector).bit_count()%2 == (bits(smalltab[inner[0]])&vector).bit_count()%2
    rough=np.ones(B+1,bool)
    rough[:B//8+1] = False
    rough[limit:] = False
    for q in range(2,z+1):
        if small[q]:
            rough[q::q]=False
    table=char_table(B,mods)
    flags=[]
    for vec in vectors:
        f=np.zeros(B+1,dtype=bool)
        for j in range(m):
            if vec>>j&1:
                f ^= table[:,j]
        flags.append(f&rough)
    flag=np.logical_xor.reduce(table[:,chosen],axis=1)
    assert np.array_equal(flags[0],flag&rough)
    both=two_sided(B,flags)
    result=score(B,rough,flag)
    # Compare the full binary rank to the dimension allowed by all composites.
    packed=np.packbits(table,axis=1,bitorder='little')
    points=[]
    prime=primes_upto(B)
    for n in (B//2+2,5*B//8,3*B//4,7*B//8,B):
        lo=n//4+1
        p=np.flatnonzero(prime[lo:n-lo])+lo
        b=(n-p)[rough[n-p]]
        span = {}
        for i in b:
            insert(span,int.from_bytes(packed[i].tobytes(),'little'))
        negatives=int(flag[b].sum())
        # Audit only now. The complement may have repeats of a factor.
        control={}
        for i in b[~prime[b]]:
            insert(control,int.from_bytes(packed[i].tobytes(),'little'))
        true=int(prime[b].sum())
        assert negatives<=true and len(control)<=len(matrix)
        assert len(span)-len(matrix)<=true
        assert (result['zeros'] or negatives>0)
        points.append(dict(N=n,rows=len(b),rank=len(span),null_rank=len(control),
                           lower=max(0,len(span)-len(matrix)),negative=negatives,true=true))
    assert not any((row&~prime).any() for row in flags)
    window = (np.arange(B+1)>B//8)&(np.arange(B+1)<limit)
    bad=np.flatnonzero(window&flag&~prime)
    nomatch=np.flatnonzero(rough&table[:,0]&~prime)
    # Independently check Euler's criterion for a representative set.
    for i in inner+[r['N']//2 for r in points]:
        assert bool(flag[i])==(sum(pow(i,(mods[j]-1)//2,mods[j])!=1 for j in chosen)%2==1)
    return dict(B=B,z=z,U=U,K=K,span=len(matrix),columns=m,first_modulus=mods[0],
                character=[mods[i] for i in chosen],common_bit=bool(flag[inner[0]]),
                vectors_hex=[hex(v) for v in vectors],two_sided=both,
                covered=B//4-result['zeros'],targets=B//4,score=result,points=points,
                unsieved_false=int(len(bad)),unsieved_first=int(bad[0]) if len(bad) else None,
                raw_false=int(len(nomatch)),raw_first=int(nomatch[0]) if len(nomatch) else None)


if __name__=='__main__':
    assert __debug__
    print(json.dumps([experiment(2**k) for k in range(12,19)],indent=1))
