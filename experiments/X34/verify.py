"""Independent checkout verifier. Standard library; does not import the search code."""
from collections import Counter,defaultdict
from functools import reduce,lru_cache
import hashlib
from itertools import combinations, permutations, product
import json
from math import gcd,isqrt,prod
from operator import xor
from pathlib import Path

HERE=Path(__file__).resolve().parent
A={0,30,29,27,23,15,7}


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


def save(name,value):
    (HERE/(name+'.json')).write_text(json.dumps(value,ensure_ascii=False,sort_keys=True,
                                         separators=(',',':'))+'\n')


def bits(v,d):
    return [v>>j&1 for j in range(d)]


def sums(words,d):
    return [len(words)]+[sum(x>>j&1 for x in words) for j in range(d)]


def full(q):
    """All possible multisets of 2q rows, even allowing unlimited capacities."""
    target=[2*q]+[q]*5
    from itertools import combinations_with_replacement
    for seq in combinations_with_replacement(sorted(A),2*q):
        if sums(seq,5)==target:
            return seq


def five():
    witnesses={q:full(q) for q in (1,2,3,4,5)}
    assert [q for q,s in witnesses.items() if s]==[3,4]
    assert all(max(Counter(s).values())<=q for q,s in witnesses.items() if s)
    signed=sums([0,23,15],5)
    assert [a-b for a,b in zip(signed,sums([7],5))]==[2,1,1,1,1,1]
    for j in range(5):
        assert (31^(1<<j)) in A
    return witnesses


@lru_cache(maxsize=128)
def prime(n):
    return n>1 and all(n%j for j in range(2,isqrt(n)+1))


def sample(n,k):
    # Sieve in the opposite order, then compare to the trial-division truth on hits.
    isp=bytearray(b'\1')*n
    isp[0:2]=b'\0\0'
    for p in range(2,isqrt(n-1)+1):
        if isp[p]:
            isp[p*p::p]=bytes((n-1-p*p)//p+1)
    mod=prod(p for p in range(2,isqrt(n)+1) if p**k<=n and isp[p])
    x=[v for v in range(isqrt(n)+1,n//2) if gcd(v*(n-v),mod)==1]
    buckets=defaultdict(list)
    for v in x:
        buckets[v%210].append(v)
    rotated={v:g[i-1] for g in buckets.values() for i,v in enumerate(g)}
    assert len(set(rotated.values()))==len(x) and not any(v==rotated[v] for v in x)
    return isp,x,rotated


def check_tile(r,isp,x,rot,k):
    assert r['x']==x and r['left']==[isp[v] for v in x]
    n=r['n']
    right=[v if rot is None else rot[v] for v in x]
    assert [prime(v) for v in x]==r['left'] and [prime(n-v) for v in right]==r['right']
    assert all(gcd(v*(n-v),prod(p for p in range(2,30) if prime(p) and p**k<=n))==1 for v in x)
    assert sum(a*b for a,b in zip(r['left'],r['right']))==r['count']>0
    d=r['d']
    words=[(v>>1)%2**d for v in x]
    caps=Counter(u for u,l in zip(words,r['left']) if not l)
    y=sums([u for u,b in zip(words,r['right']) if b],d)
    assert [caps[j] for j in range(1<<d)]==r['capacity'] and y==r['report']
    half=[w for w,v in r['half'] for _ in range(v)]
    assert all(c<=2*caps[w] for w,c in Counter(half).items())
    assert sums(half,d)==[2*a for a in y]
    for j,choice in enumerate(r['drop']):
        observed=sums(choice,d)
        assert not (Counter(choice)-caps)
        assert all(u==v for i,(u,v) in enumerate(zip(observed,y)) if i!=1+j)
    assert all(sums(s,d)!=y for s in combinations(list(caps.elements()),y[0]))
    if d==4:
        pos,neg=r['signed']
        assert set(pos+neg)<=set(caps) and [u-v for u,v in zip(sums(pos,d),sums(neg,d))]==y


def run34(n,group,x,isp,rot,params,examples):
    expected=[]
    price=Counter()
    width=params['tile']
    for i,xx in group.items():
        words=[(v>>1)%16 for v in xx]
        low=[u for u,v in zip(words,xx) if not isp[v]]
        high=[u for u,v in zip(words,xx) if isp[n-(v if rot is None else rot[v])]]
        if (n,i) in examples:
            for e in examples[n,i]:
                check_tile(e,isp,xx,rot,params['k'])
        price['tiles']+=1
        cost=4*len(xx).bit_length()
        price['full_bits']+=cost
        # Independent test: all safe letters must form one parity class,
        # then use the overdetermined parity/agreements count on that class.
        c=Counter(u%8 for u in low)
        if len(c)==4 and len({sum(bits(u,3))%2 for u in c})==1:
            price.update(selected=1,selected_bits=cost,queried_rows=len(xx))
            z={v:sum(2-sum(bits((v^w)%8,3)) for w in high) for v in c}
            if all(0<=b<=2*c[v] for v,b in z.items()) and any(b%2 for b in z.values()):
                expected.append([n,i,3])
        if len(high)!=2 or high[0]^high[1]!=15:
            continue
        B=set(low)
        diff={a^b for a,b in combinations(B,2)}
        if 15 in diff or not {7,11,13,14}<=diff:
            continue
        if not any(sums(row,4)==[4,2,2,2,2] for row in combinations(B,4)):
            continue
        # p+q+r-s = all ones, checked independently with pair sums.
        pairs={tuple(x+y for x,y in zip(bits(a,4),bits(b,4))) for a in B for b in B}
        if any(tuple(1+x-y for x,y in zip(bits(s,4),bits(r,4))) in pairs for s in B for r in B):
            expected.append([n,i,4])
    return sorted(expected),price


def transform(order,z):
    """Find the affine bit readouts by exhaustive search over 64 forms."""
    src=order+[z]
    dst=[0,30,29,27,23,15,7]
    def f(m,b,u):
        return (bin(m&u).count('1')+b)%2
    coeff=[]
    for j in range(5):
        ok=[(m,b) for m in range(32) for b in (0,1) if
            all(f(m,b,u)==(v>>j&1) for u,v in zip(src,dst))]
        assert len(ok)==1
        coeff+=ok
    table=[sum(f(m,b,v)<<j for j,(m,b) in enumerate(coeff)) for v in range(32)]
    assert sorted(table)==list(range(32))
    return table,coeff


def run5(n,group,x,isp,rot,row):
    hits={r['i']:r for r in row['hits']}
    got={}
    met=Counter()
    first=None
    for i,xx in group.items():
        met['tiles']+=1
        safe=sorted({(v//2)%32 for v in xx if not isp[v]})
        if len(safe)!=7:
            continue
        circuits=[s for s in combinations(safe,6) if not reduce(xor,s)
                  and all(reduce(xor,q) for q in combinations(s,4))]
        if not circuits:
            continue
        assert len(circuits)==1
        c=list(circuits[0])
        z=next(iter(set(safe)-set(c)))
        if z^c[0] in {u^v for u,v in combinations(c,2)}:
            continue
        met.update(maps=1,right_bits=len(xx).bit_length())
        right=[v for v in xx if isp[n-(v if rot is None else rot[v])]]
        if len(right)!=2:
            continue
        met.update(two=1,right_bits=5)
        u,v=[(v//2)%32 for v in right]
        dx=u^v
        # Enumerate the full orbit independently of the selected-map shortcut.
        ok=[a for a in permutations(c) if a[0]^a[4]^a[5]^z==dx]
        assert len(ok) in (0,72)
        assert bool(ok)==(dx not in {a^b for a in safe for b in safe})
        if not ok:
            continue
        h=hits[i]
        assert tuple(h['order']) in ok and h['dx']==dx and h['z']==z
        assert h['first']==(tuple(c) in ok)
        table,coeff=transform(h['order'],h['z'])
        assert {table[b] for b in safe}==A
        assert sums([table[u],table[v]],5)==[2,1,1,1,1,1]
        assert all(isp[v]==prime(v) and isp[n-v]==prime(n-v) for v in xx)
        g=sum(isp[v] for v in right)
        assert g==h['pairs']>=1
        got[i]=g
        met.update(fixed=int(h['first']),union=1,baseline=1,pairs=g)
        if not first:
            first=dict(n=n,i=i,safe=safe,dx=dx,order=h['order'],z=z,coeff=coeff,addresses=xx,
                       lower=[isp[v] for v in xx],right=right,actual=[[v,n-v] for v in right if isp[v]])
    assert set(got)==set(hits)
    assert all(met[k]==row['stats'][k] for k in row['stats'])
    return first


def verify():
    out={'scales':five()}
    for name in ('first','test','lift'):
        params=read('lift-plan' if name=='lift' else 'plan')
        data=read(name)
        power='bases' if name=='lift' else name
        grid=[(1<<p)+a for p in params[power] for a in params['offsets']]
        checked={}
        arms=('real','rotation')
        for label in arms:
            arm=data[label]
            assert [r['n'] for r in arm['runs']]==grid
            if name!='lift':
                assert len(set(tuple(h) for h in arm['hits']))==len(arm['hits'])
            checked[label]=Counter()
        sample_hit={}
        for j,n in enumerate(grid):
            isp,x,rot=sample(n,params['k'])
            group=defaultdict(list)
            for v in x:
                group[v//params['tile']].append(v)
            for label in arms:
                arm=data[label]
                row=arm['runs'][j]
                rmap=None if label=='real' else rot
                if name=='lift':
                    first=run5(n,group,x,isp,rmap,row)
                    if first:
                        sample_hit.setdefault(label,first)
                    checked[label].update(row['stats'])
                    checked[label]['sums']+=int(bool(first))
                else:
                    examples=defaultdict(list)
                    for r in row['first']:
                        examples[n,r['tile']].append(r)
                    expected,price=run34(n,group,x,isp,rmap,params,examples)
                    assert expected==sorted(h for h in arm['hits'] if h[0]==n)
                    assert row['three']==sum(a[-1]==3 for a in expected)
                    assert row['four']==sum(a[-1]==4 for a in expected)
                    assert all(row[k]==v for k,v in price.items())
                    checked[label].update(price)
                    checked[label].update(three=row['three'],four=row['four'])
        for label in arms:
            assert all(data[label]['total'][k]==v for k,v in checked[label].items())
        out[name]=dict(checked=checked,examples=sample_hit)
        print(name,dict(checked['real']),flush=True)
    return out


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    save('verified',verify())
