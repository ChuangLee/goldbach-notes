"""Independent integer and future-answer checks. No production code imported."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement,combinations,permutations
from math import gcd,lcm,prod
from verify import read,sums,save


def mask(seq):
    return sum(1<<i for i in set(seq))


def members(s):
    while s:
        k=s&-s
        yield k.bit_length()-1
        s-=k


@lru_cache(None)
def fillings(d,q):
    return [a for a in combinations_with_replacement(range(1<<d),2*q)
            if sums(a,d)==[2*q]+[q]*d]


def irreducible(d):
    atoms=[]
    for q in range(1,d):
        for a in fillings(d,q):
            if not any(not (Counter(b)-Counter(a)) for b in atoms):
                atoms.append(a)
    return atoms


def kernel_on(cells,d):
    """Compute one rational dependence on a proposed circuit support."""
    m=[[Fraction(1)]*len(cells)]
    m.extend([Fraction(i>>j&1) for i in cells] for j in range(d-1))
    piv=[]
    for k in range(len(cells)):
        r=len(piv)
        if r==d:
            break
        j=next((i for i in range(r,d) if m[i][k]),None)
        if j is None:
            continue
        m[j],m[r]=m[r],m[j]
        m[r]=[v/m[r][k] for v in m[r]]
        for i in range(d):
            if i!=r:
                m[i]=[a-m[i][k]*b for a,b in zip(m[i],m[r])]
        piv.append(k)
    left=set(range(len(cells)))-set(piv)
    if len(left)!=1:
        return
    f=left.pop()
    v=[Fraction(1)]*len(cells)
    for i,j in enumerate(piv):
        v[j]=-m[i][f]
    if all(v):
        scale=lcm(*(z.denominator for z in v))
        return [int(z*scale) for z in v]


def det(rows):
    # Leibniz; independent of the cofactor routine in balance.py.
    return sum((-1)**sum(x>y for x,y in combinations(p,2))*prod(r[j] for r,j in zip(rows,p))
               for p in permutations(range(len(rows))))


def verify_lines(d,words):
    n=1<<(d-1)
    lines=[]
    for k in range(2,d+2):
        for cells in combinations(range(n),k):
            z=kernel_on(cells,d)
            if z:
                for sign in (-1,1):
                    row=[0]*n
                    for i,v in zip(cells,z):
                        row[i]=v*sign
                    lines.append(row)
    codes=[]
    for a in lines:
        code=tuple(sorted((i if v>0 else 2*n-1-i) for i,v in enumerate(a) for _ in range(abs(v))))
        codes.append(code)
    assert sorted(codes)==sorted(a for a in words if len(a)>2)
    free=[i for i in range(n) if i.bit_count()>=2]
    nonzero=Counter()
    for k in range(1,len(free)+1):
        for g in combinations(lines,k):
            if not all(min(s)>=0 or max(s)<=0 for s in zip(*g)):
                continue
            den=gcd(*(abs(det([[a[j] for j in cols] for a in g])) for cols in combinations(free,k)))
            if den:
                nonzero[k,den]+=1
                assert den==1
    return [[k,den,n] for (k,den),n in sorted(nonzero.items())]


@lru_cache(None)
def truth(d,q):
    if q in (5,6):
        return bytearray((x&y if q==5 else x|y) for x,y in zip(truth(d,2),truth(d,3)))
    n=1<<d
    table=bytearray(1<<n)
    for words in fillings(d,q):
        table[mask(words)]=1
    for i in range(len(table)):
        if not table[i]:
            table[i]=int(any(table[i^(1<<j)] for j in members(i)))
    return table


def subsets(u):
    v=u
    while True:
        yield v
        if v==0:
            return
        v=(v-1)&u


def orbit(u,d):
    out=set()
    for p in permutations(range(d)):
        sites=[sum(((i>>j)&1)<<k for j,k in enumerate(p)) for i in members(u)]
        for shift in range(1<<d):
            out.add(mask(i^shift for i in sites))
    return out


def from_moves(d,u):
    """Propagate observable single-bit differences back through all additions.
    Values in each column describe the fate of every possible extra letter.
    """
    qlist=[1,2] if d==3 else [1,2,3,5,6]
    observable=[]
    for q in qlist:
        table=truth(d,q)
        seen={}
        for v in subsets(u):
            row=0
            if not table[v]:
                for i in members(u^v):
                    w=v|1<<i
                    if table[w]:
                        row|=1<<i
                    else:
                        row|=seen[w]
            seen[v]=row
        observable.append(seen)
    requirements=set()
    for v in subsets(u):
        relevant=0
        for table in observable:
            relevant|=table[v]
        for i in members(relevant):
            requirements.add(sum(1<<j for j,t in enumerate(observable) if t[v]>>i&1))
    out=[]
    for k in range(len(qlist)+1):
        for s in combinations(range(len(qlist)),k):
            if all(mask(s)&r for r in requirements):
                answers=[qlist[i] for i in s]
                if not any(set(p)<=set(answers) for p in out):
                    out.append(answers)
    return out


def check(d,row):
    words=irreducible(d)
    g=row['generators']
    assert words==[tuple(w) for q,part in g['atoms'] for w in part]
    assert verify_lines(d,words)==g['sectors'] and not g['residues']
    seen=set()
    levels=Counter()
    gain=Counter()
    states=0
    for r in row['representatives']:
        u=r['u']
        group=orbit(u,d)
        assert len(group)==r['size'] and not group&seen and min(group)==u
        seen.update(group)
        states+=1<<u.bit_count()
        menus=from_moves(d,u)
        assert menus==r['menus']
        assert r['one']==any(set(s)<={1} for s in menus)
        if r['failure']:
            q,a,b,x=r['failure']
            assert set(a)|{x}==set(b) and not mask(b)&~u
            assert not u>>((1<<d)-1-x)&1 and truth(d,q)[mask(b)] and not truth(d,q)[mask(a)]
        restricted=min(len(m) for m in menus if set(m)<={1,2,3})
        complete=min(map(len,menus))
        levels[complete]+=len(group)
        if restricted!=complete:
            gain[restricted,complete]+=len(group)
    assert len(seen)==1<<(1<<d)
    assert all(row['summary']['least_'+str(k)]==v for k,v in levels.items())
    return dict(fills=[len(fillings(d,q)) for q in range(1,d)],atoms=len(words),
                alphabets=len(seen),states=states,least=sorted(levels.items()),
                reduction=[[*k,n] for k,n in sorted(gain.items())])


if __name__=='__main__':
    result={}
    for k,r in read('scale-menu').items():
        result[k]=check(int(k),r)
        print(k,result[k],flush=True)
    save('scale-check',result)
