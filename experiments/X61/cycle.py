"""构造 CYCLE 的真实 K! 行二选一组，用 Pratt 证明检查全部素数。"""
import functools, itertools, random, math, json, sys, pathlib, hashlib
from collections import Counter

ROOT=pathlib.Path(__file__).resolve().parent
SMALL=[p for p in range(2,300) if all(p%d!=0 for d in range(2,math.isqrt(p)+1))]
BASES=(2,325,9375,28178,450775,9780504,1795265022)
def probable(n):
    if n<=1: return False
    if n<300: return n in SMALL
    if any(n%p==0 for p in SMALL): return False
    d=n-1
    s=0
    while d%2==0:
        d//=2
        s+=1
    for a in BASES:
        if not a%n: continue
        y=pow(a,d,n)
        if y==1 or y==n-1: continue
        for _ in range(s-1):
            y=y*y%n
            if y==n-1: break
        else: return False
    return True

def nthroot(n,k):
    lo=1
    hi=1<<((n.bit_length()+k-1)//k)
    while hi>lo+1:
        m=(lo+hi)//2
        if m**k<=n: lo=m
        else: hi=m
    return lo

@functools.lru_cache(None)
def permutations(S):
    if not S:return ((),)
    out=[]
    for c in range(len(S)):
        for w in itertools.permutations(S[1:],c):
            u=S[:1]+''.join(w)
            for r in permutations(''.join(x for x in S if x not in u)):
                out.append((u,)+r)
    return tuple(out)

def settings(k,seed):
    N=math.prod(p for p in SMALL if p<=47)*(1 if seed<100 else 23)
    X=5*N//8
    b={3:66,4:74,5:79,6:82}.get(k,80)
    U=nthroot(pow(X,b),100)
    Q=nthroot(82*X//100,k)
    return N,X,b,U,Q

def find(k,seed):
    N,X,b,U,Q=settings(k,seed)
    rng=random.Random(seed)
    S='12345678'[:k]
    cyc={u for r in permutations(S) for u in r}
    paths=[]
    chosen={}
    # 同一长度按固定种子打乱，先放较短循环使一条新行只剩最后的候选。
    for size in range(1,k+1):
        p=sorted(u for u in cyc if len(u)==size)
        rng.shuffle(p)
        paths.extend(p)
    tentative_pairs=Counter()
    used=set()
    for u in paths:
        left=''.join(x for x in S if x not in u)
        needs=[math.prod(chosen[v] for v in r) for r in permutations(left) if all(v in chosen for v in r)]
        rng.shuffle(needs)
        y=Q**len(u)
        width=(y//100 if len(u)==1 else 6*y//100)
        maxsteps=min(200000,8*width)
        if width<1:return None
        for t in range(maxsteps):
            v=rng.randint(y-width,y+width)|1
            if v in used or not probable(v):continue
            if all(67*X<100*v*m<98*X and probable(N-v*m) for m in needs):
                chosen[u]=v
                used.add(v)
                break
        else:return None
        tentative_pairs[len(needs)]+=t+1
    return dict(k=k,seed=seed,N=N,X=X,U=U,b100=b,Q=Q,labels=dict(sorted(chosen.items())),
                proposals=dict(sorted(tentative_pairs.items())))

# 所有最终素性检验用递归 p−1 全分解与满阶元。上面的快速筛只用于搜索。
def factors(n, rng):
    if n==1:return []
    for p in SMALL:
        if n%p==0:return [p]+factors(n//p,rng)
    if probable(n):return [n]
    while True:
        t=rng.randrange(1,n)
        x=rng.randrange(1,n)
        y=x
        for _ in range(200000):
            x=(x*x+t)%n
            y=(y*y+t)%n
            y=(y*y+t)%n
            d=math.gcd(x-y,n)
            if d==n: break
            if d>1: return factors(d,rng)+factors(n//d,rng)

def certificate(n,c,rng):
    if n==2 or n in c:return
    f=sorted(factors(n-1,rng))
    for p in f: certificate(p,c,rng)
    for g in range(2,5000):
        if pow(g,n-1,n)==1 and all(pow(g,(n-1)//p,n)!=1 for p in set(f)):
            c[n]=[g,f]
            return
    raise ValueError(n)

def prove(c):
    passed={2}
    for n,(g,f) in sorted((int(n),z) for n,z in c.items()):
        assert all(p in passed for p in f)
        assert math.prod(f)==n-1 and pow(g,n-1,n)==1
        assert all(pow(g,(n-1)//p,n)!=1 for p in set(f))
        passed.add(n)
    return passed

def describe(rec,passed=None):
    k,N,X,U,Q=(rec[z] for z in ('k','N','X','U','Q'))
    b=rec.get('b1000',10*rec.get('b100',0))
    assert 3*X<=2*N and 20*N<=33*X
    assert U**1000<=X**b<(U+1)**1000
    labels=rec['labels']
    assert len(set(labels.values()))==len(labels)
    S='12345678'[:k]
    rows=permutations(S)
    assert len(rows)==math.factorial(k)
    assert set(labels)=={u for r in rows for u in r}
    need=set(labels.values())
    delta=Counter()
    low=set()
    units=set()
    numbers=[]
    g=0
    for row in rows:
        nums=[labels[u] for u in row]
        n=math.prod(nums)
        assert 67*X<100*n<98*X and n not in units
        units.add(n)
        need.add(N-n)
        sign=1 if len(row)%2 else -1
        if len(row)==1:g+=sign
        numbers.append([n,N-n,sign,list(row)])
        for bit in itertools.product((0,1),repeat=len(nums)):
            d=math.prod(v for v,b in zip(nums,bit) if b)
            t=sum(len(v) for v,b in zip(row,bit) if b)
            assert (d<=U)==(t<=k-2)
            delta[d]+=sign
            if d<=U:low.add(d)
    if passed is not None:assert need<=passed
    assert all(delta[d]==0 for d in low)
    assert g==math.factorial(k-1)
    first=min(d for d in delta if delta[d])
    assert first>U
    return dict(row_count=len(numbers),support=len(need),low_divisors=len(low),
                first_detection=[first,delta[first]],prime_gap=g,
                positive=sum(1 for a in numbers if a[2]>0),
                digest=hashlib.sha256(json.dumps(numbers).encode()).hexdigest(),
                examples=numbers[:4]), need

def main():
    certfile=ROOT/'pratt.json'
    data=ROOT/'cycle.json'
    if '--verify' in sys.argv:
        passed=prove(json.loads(certfile.read_text()))
        group=json.loads(data.read_text())
        for r in group:
            check,need=describe(r,passed)
            assert check==r['test']
            print('verified',r['k'],r['seed'],check['row_count'],check['low_divisors'],check['prime_gap'])
        return
    group=[]
    c={}
    rng=random.Random(71)
    for k,start in ((4,3),(5,27),(5,111)):
        for seed in range(start,start+40):
            r=find(k,seed)
            if r is not None:break
        assert r is not None
        test,need=describe(r)
        print('found',k,seed,test,flush=True)
        for p in sorted(need):certificate(p,c,rng)
        r['test']=test
        group.append(r)
        describe(r,prove(c))
    data.write_text(json.dumps(group,indent=2)+'\n')
    certfile.write_text(json.dumps(dict(sorted(c.items())),separators=(',',':'))+'\n')
if __name__=='__main__':main()
