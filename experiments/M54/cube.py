"""An integer extension problem on disjoint tuples. No floating point packages."""
from collections import Counter
import hashlib
from itertools import product
import json
from ghost import sets


def tuples(U,k,h):
    """Use only the rough set. Delete a site on first use, in increasing start order."""
    available = set(U)
    for x in U:
        if x not in available:
            continue
        row = tuple(x+i*h for i in range(k))
        if all(y in available for y in row):
            available.difference_update(row)
            yield row


def transform(data, matrix):
    """Apply the same integer matrix on each ternary axis of a flattened tensor."""
    z = list(data)
    step = 1
    while step < len(z):
        for base in range(0,len(z),3*step):
            for i in range(base,base+step):
                x,y,w = z[i],z[i+step],z[i+2*step]
                z[i],z[i+step],z[i+2*step] = [a*x+b*y+c*w for a,b,c in matrix]
        step *= 3
    assert step == len(z)
    return z


# Observations (U,V,B) and inferred disjoint states (left only, right only, neither).
TO_CELLS = ((1,-1,0),(0,0,1),(0,1,-1))
TO_READS = ((1,1,1),(0,1,1),(0,1,0))


def observations(rows, V, B):
    """Count all 3^k words. Each site is queried at most once inside each word."""
    k = len(rows[0])
    def bitmap(j,S):
        buf = bytearray((len(rows)+7)//8)
        for i,row in enumerate(rows):
            if row[j] in S:
                buf[i//8] |= 1<<(i%8)
        return int.from_bytes(buf,'little')
    words = [(1<<len(rows))-1]
    for j in range(k):
        a,b = bitmap(j,V),bitmap(j,B)
        words = [x&mask for x in words for mask in (-1,a,b)]
    return [w.bit_count() for w in words]


def dot_index(word, alphabet):
    v = 0
    for s in word:
        v = 3*v + alphabet.index(s)
    return v


def decode(cf,k):
    """Canonical realization on the ordered tuples. P denotes a paired site."""
    for name,n in zip(product('LRD',repeat=k), cf):
        for _ in range(n):
            yield ''.join(name)


def verify(rows, states, target):
    """Expand actual 0/1 assignments on physical addresses, then read the table again."""
    assert len(rows) == len(states)
    right,composite = set(),set()
    for row,pattern in zip(rows,states):
        assert len(row) == len(pattern)
        for x,s in zip(row,pattern):
            assert s in 'LRDP'
            if s in 'RD':
                composite.add(x)
            if s in 'RP':
                right.add(x)
    assert observations(rows,composite,right) == target
    return len(right-composite)


def inspect(n,k,h,base):
    U,V,B = base
    rows = list(tuples(U,k,h))
    sites = {x for row in rows for x in row}
    assert len(sites)==k*len(rows)
    raw = observations(rows,V,B)
    z = transform(raw,TO_CELLS)
    gap = -z[-1]
    if gap<=0:
        return None
    good = []
    for choice in product("VB",repeat=k):
        label = ''.join(choice)
        index = dot_index(label,'UVB')
        delta = gap*(-1)**label.count('B')
        target = raw.copy()
        target[index] += delta
        fake = transform(target,TO_CELLS)
        if min(fake)<0:
            return None
        assert transform(fake,TO_READS)==target and sum(fake)==len(rows)
        assert verify(rows,list(decode(fake,k)),target)==0
        good.append([label,index,delta])
    # Each correction individually costs gap. Average any gap of them when gap<=2^k.
    integer = raw.copy()
    for i in range(gap):
        _,j,d = good[i%len(good)]
        integer[j] += 1 if d>0 else -1
    balanced = transform(integer,TO_CELLS)
    assert min(balanced)>=0 and verify(rows,list(decode(balanced,k)),integer)==0
    # The first site is P, the rest D. One such row contributes LDD...+RDD...-DDD...
    sharp = z.copy()
    for s,coef in zip('LRD',(1,1,-1)):
        sharp[dot_index(s+'D'*(k-1),'LRD')] -= gap*coef
    assert min(sharp)>=0
    states = ['P'+'D'*(k-1)]*gap + list(decode(sharp,k))
    assert verify(rows,states,raw) == gap
    # Unmask for the audit only.
    hits = len((B-V)&sites)
    assert hits >= gap
    return dict(N=n,k=k,h=h,tuples=len(rows),sites=len(sites),
                rows_sha256=hashlib.sha256(json.dumps(rows).encode()).hexdigest(),
                raw_UVB=raw,signed_LRD=z,full_word_sum=[sum(raw[j] for _,j,d in good if d*s>0)
                                                        for s in (1,-1)],
                omissions=good,integer_change=[j for j in range(len(raw)) if raw[j]!=integer[j]],
                linf_integer=(gap+2**k-1)//2**k,sharp_LRD=sharp,added_P=gap,actual=hits)


def base_sets(n):
    U,V,B,_ = sets(n)
    return U,set(V),set(B)


def discover(n,k):
    """Find all qualifying steps among the first 144 multiples of 210."""
    base = base_sets(n)
    out = []
    for h in range(210,145*210,210):
        if (k-1)*h >= n//32:
            continue
        item = inspect(n,k,h,base)
        if item:
            out.append((item['added_P'],h))
    return sorted(out,reverse=True)


if __name__ == '__main__':
    cases = [(2**24,3,11550),(2**25,3,10920),(2**25,4,30030),(2**26,4,5040)]
    result = []
    for n,k,h in cases:
        row = inspect(n,k,h,base_sets(n))
        assert row
        result.append(row)
    print(json.dumps(result,separators=(',',':')))
