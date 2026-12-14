"""Finite block experiments. A failed Fermat congruence is always one-sided."""
from math import gcd, prod, lcm, log2
from pathlib import Path
import json
from power import primes, certificate, cheb

BASE = Path(__file__).parent
SMALL = primes(1000)
WHEEL = prod(SMALL)


def maybe(n):
    if n < 1001:
        return n in SMALL
    return gcd(n, WHEEL) == 1 and pow(2,n-1,n) == pow(3,n-1,n) == 1


def pool(count):
    # P=2Q+1. Prove Q by Proth, P via the factor Q of P-1.
    d, table = 65535, []
    while len(table) < count:
        d += 2
        p = (d << 45) + 3
        if maybe(p) and maybe(p//2):
            u = certificate(d, 44, 1)
            assert pow(2, p-1, p) == gcd(p, 3) == 1
            table.append((p,u))
    return table


def one(p, m, v, r):
    # After cancellation gcd(v,r)=1. Either orientation gives a positive r.
    for a in range((-r * pow(p, -1, v)) % v, m*v, v):
        x = (a*p+r)//v
        if x % 2 and maybe(x) and maybe(m*p-x):
            return [r, v, a, x]


def first(p, m, V, bound=4096):
    for r in range(1, bound+1):
        for v in range(1,V+1):
            if gcd(v,r)==1:
                hit = one(p,m,v,r)
                if hit:
                    return hit
    raise ArithmeticError('raise exploration bound')


def conditional(table, V, m, limit):
    # Mask j means no unresolved pair for primitive denominator j+1.
    # Order constraints by the largest conditional information increment.
    masks = []
    for p,_ in table:
        masks.append(sum(1<<(v-1) for v in range(1,V+1)
                         if not any(one(p,m,v,r) for r in range(1,limit+1) if gcd(v,r)==1)))
    alive, todo, steps = masks, list(range(V)), []
    while todo:
        n, i = min((sum((row>>j)&1 for row in alive),j) for j in todo)
        steps.append([i+1, len(alive), n, round(log2(len(alive)/n),6) if n else None])
        todo.remove(i)
        alive = [row for row in alive if row>>i&1]
        if not n:
            break
    return masks, {'bound':limit,'v_before_after_bits':steps,
                   'single':[sum((r>>j)&1 for r in masks) for j in range(V)]}


def split(n):
    if n==1:
        return []
    for f in SMALL:
        if n%f==0:
            return [f]+split(n//f)
    if maybe(n):
        return [n]
    # Small factors for the recursive Lucas certificates only.
    for c in range(1,16):
        x = y = 2
        for _ in range(300000):
            x = (x*x+c)%n
            y = (y*y+c)%n
            y = (y*y+c)%n
            d = gcd(x-y,n)
            if d>1:
                if d<n:
                    return split(d)+split(n//d)
                break
    raise ArithmeticError(n)


def prove(n, tree):
    if n<=1000:
        assert n in SMALL
    elif str(n) not in tree:
        fac = sorted(split(n-1))
        for f in set(fac):
            prove(f,tree)
        u = next(u for u in range(2,1024) if pow(u,n-1,n)==1 and all(
            gcd(n,pow(u,(n-1)//f,n)-1)==1 for f in set(fac)))
        tree[str(n)] = [u,fac]


def rational():
    table = pool(1024)
    masks, info = conditional(table,12,4,128)
    rows = [[str(p),u,mask] for (p,u),mask in zip(table,masks)]
    tree, tests = {}, []
    for m,V in [(4,12),(8192,1)]:
        hits = [first(p,m,V) for p,_ in table]
        i = max(range(len(table)), key=lambda j:hits[j][0])
        p = table[i][0]
        r,v,a,x = hits[i]
        y = m*p-x
        for t in [p,p//2,x,y]:
            prove(t,tree)
        tests.append(dict(m=m,V=V,index=i,P=str(p),N=str(m*p),r=r,v=v,a=a,
                          pair=[str(x),str(y)],top_count=sum(h[0]==r for h in hits)))
        for row,hit in zip(rows,hits):
            row.extend(hit[:3])
    doc = dict(fields=['P','proth_Q','v_mask','r4','v4','a4','r8192','v8192','a8192'],
               rows=rows)
    (BASE/'pool.json').write_text(json.dumps(doc,separators=(',',':'))+'\n')
    return dict(filter=info,winners=tests,pratt=tree)


def smooth(n, sign):
    # n-1 or n+1 is smooth. Exhibit one multiplicative/trace witness per prime.
    order = n-sign
    s = order
    fs = []
    for p in SMALL:
        if s%p==0:
            fs.append(p)
            while s%p==0:
                s//=p
    assert s==1
    def ok(u,p):
        if sign==1:
            return pow(u,order,n)==1 and gcd(n,pow(u,order//p,n)-1)==1
        return gcd(u*u-4,n)==1 and cheb(u,order,n)==2 and gcd(n,cheb(u,order//p,n)-2)==1
    return [[p,next(u for u in range(2,4096) if ok(u,p))] for p in fs]


def escape(n,start=1):
    for b in range(start,1000):
        if n%b:
            continue
        for a in range(1,b):
            if gcd(a,b)>1:
                continue
            x = a*(n//b)+1
            y = n-x
            if maybe(x) and maybe(y):
                return dict(b=b,a=a,pair=[str(x),str(y)],plus=smooth(x,1),minus=smooth(y,-1))
    raise ArithmeticError(n)


def grids():
    # A single grid. Superpose the sets of possible sums by shifting a bitset.
    w = prod(primes(251))
    cap = 20000
    left = [j for j in range(1,cap+1) if maybe(w*j+1)]
    right = sum(1<<j for j in range(1,cap+1) if maybe(w*j-1))
    hit = 0
    for j in left:
        hit |= right << j
    m = ((~hit)&((1<<(cap+1))-1)).bit_length()-1
    grid = dict(z=251,cap=cap,m=m,N=str(m*w),escape=escape(m*w))
    # All rational grids through height 97.
    z = 97
    base = prod(primes(z))*lcm(*range(1,z+1))
    def live(t):
        for b in range(2,z+1):
            d = base*t//b
            for a in range(1,b):
                if gcd(a,b)==1 and maybe(a*d+1) and maybe((b-a)*d-1):
                    return True
        return False
    t = next(t for t in range(1,1001) if not live(t))
    n = base*t
    return grid,dict(z=z,t=t,N=str(n),escape=escape(n,z+1))


def run():
    d = rational()
    d['grid'],d['farey'] = grids()
    (BASE/'windows.json').write_text(json.dumps(d,indent=1)+'\n')
    print(d['filter'],d['winners'],d['grid']['m'],d['farey']['t'],flush=True)


if __name__=='__main__':
    run()
